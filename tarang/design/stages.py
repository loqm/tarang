"""The stages of a design run, from materials to layout.

Each stage asks only for the settings it needs, does its work, saves its files in the
run folder, prints a summary and returns a dict of results that later stages use. A
stage that has already run with the same settings is not repeated (its saved results
are reused); local stages are free, cloud stages are priced and confirmed first.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Any, Callable, Optional

import numpy as np

from tarang import get_logger
from tarang.design import physics
from tarang.design.config import DesignConfig
from tarang.design.ui import Prompter, parse_list
from tarang.waveguide.dispersion_mapping.snapping import same_snap

logger = get_logger(__name__)
C_UM = 2.99792458e14                 # um/s: f = C_UM / wavelength_um gives Hz


# =============================================================================== context
class Context:
    """Everything a stage needs: settings, the prompter, the run folder and saved state."""

    def __init__(self, cfg: DesignConfig, ui: Prompter, out: Path):
        self.cfg, self.ui, self.out = cfg, ui, Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.state_path = self.out / "state.json"
        self.state: dict = (json.loads(self.state_path.read_text(encoding="utf-8"))
                            if self.state_path.exists() else {"stages": {}, "spent": 0.0,
                                                              "figure_version": FIGURE_VERSION})
        self.state.setdefault("spend_log", [])
        self._media: dict = {}
        from tarang.design import visuals
        try:
            from tarang.design.config import figure_styles
            visuals.configure(cfg.run.figure_formats, cfg.run.figure_dpi, None,
                              cfg.run.figure_data, widths=cfg.run.figure_widths_in,
                              styles=[s for s in figure_styles(cfg) if s != "screen"])
        except ValueError as err:
            ui.say(f"  ({err}; using png + pdf)")
        self.stage = ""

    # ---- versions and settings added after a run was made ------------------------- #
    def record_versions(self) -> None:
        import datetime as dt
        import platform
        vers = {"python": platform.python_version()}
        for mod in ("tarang", "tidy3d", "numpy"):
            try:
                vers[mod] = __import__(mod).__version__
            except Exception:
                vers[mod] = "?"
        vers["date"] = dt.datetime.now().isoformat(timespec="seconds")
        self.state["versions"] = vers

    def apply_legacy(self) -> list[str]:
        """Use, for settings added after this run's stages were computed, the values that
        reproduce those results (see config.LEGACY); returns notes for the user."""
        from tarang.design.config import LEGACY
        notes = []
        for sec, values in LEGACY.items():
            done = self.state.get("stages", {}).get(sec, {}).get("results", {})
            if not done or done.get("skipped"):
                continue
            for key, old in values.items():
                if f"{sec}.{key}" in self.cfg.given or getattr(getattr(self.cfg, sec), key) == old:
                    continue                          # set by the user, or nothing to keep
                setattr(getattr(self.cfg, sec), key, old)
                self.cfg.given.add(f"{sec}.{key}")
                notes.append(f"{sec}.{key} = {old}: kept as in this run's saved {sec} results "
                             "(change it in design.toml to use the new default).")
        return notes

    # ---- persistence ----------------------------------------------------------------- #
    def save_state(self) -> None:
        self.state_path.write_text(json.dumps(self.state, indent=1, default=_jsonable),
                                   encoding="utf-8")
        self.cfg.save(self.out / "design.toml")

    def results(self, stage: str) -> dict:
        try:
            return self.state["stages"][stage]["results"]
        except KeyError:
            raise RuntimeError(f"Stage '{stage}' has not run yet; run it first.") from None

    @property
    def spent(self) -> float:
        return float(self.state.get("spent", 0.0))

    def add_spent(self, cost: float, what: str = "") -> None:
        import datetime as dt
        cost = float(cost)
        self.state["spent"] = self.spent + cost
        if cost > 0:
            self.state["spend_log"].append(dict(date=dt.datetime.now().isoformat(timespec="seconds"),
                                                stage=self.stage, what=what, estimate=cost))

    @property
    def budget_left(self) -> float:
        return float(self.cfg.run.max_total_cost) - self.spent

    # ---- helpers --------------------------------------------------------------------- #
    def path(self, *parts: str) -> Path:
        p = self.out.joinpath(*parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def tool(self, name: str, *args: Any) -> None:
        """Run python -m tarang.waveguide.dispersion_mapping.<name> in the run folder,
        showing its progress lines."""
        cmd = [sys.executable, "-m", f"tarang.waveguide.dispersion_mapping.{name}",
               *map(str, args)]
        self.ui.say(f"  $ {' '.join(cmd[1:])}")
        from tarang import figures
        env = dict(os.environ, PYTHONIOENCODING="utf-8",     # λ, µm on any Windows console
                   **figures.env())                          # formats, dpi, style, data
        proc = subprocess.Popen(cmd, cwd=self.out, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                                errors="replace", env=env)
        tail: list[str] = []
        try:
            for line in proc.stdout:                              # type: ignore[union-attr]
                line = line.rstrip()
                if line.strip() and not _noise(line):
                    self.ui.say("    " + line)
                tail = (tail + [line])[-30:]
        except BaseException:
            # stopped (Ctrl+C, Ctrl+Break, q): the tool got the same signal; give it a moment
            # to save what it finished, then make sure it does not run on by itself
            try:
                proc.wait(timeout=15)
            except subprocess.TimeoutExpired:
                proc.terminate()
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    proc.kill()
            raise
        if proc.wait():
            raise RuntimeError(f"{name} failed:\n" + "\n".join(tail))

    def key(self, key):
        """The solver key of a material of this design: a crystal gets its orientation
        ([stack] crystal_cut; see config.material_key)."""
        from tarang.design.config import material_key
        return material_key(self.cfg, key)

    def medium(self, key: str):
        """Material fitted over the run's band (cached for the run). A crystal is built with
        the design's orientation (an anisotropic medium)."""
        from tarang.media import get_medium
        key = self.key(key)
        if key not in self._media:
            if str(key).lower() in {"air", "none", ""}:
                import tidy3d as td
                self._media[key] = td.Medium(permittivity=1.0)
            else:
                self._media[key] = get_medium(key, wl_range=self.band)
        return self._media[key]

    @property
    def band(self) -> tuple[float, float]:
        wl, half = self.cfg.run.wavelength_um, self.cfg.run.band_um
        return round(wl - half, 4), round(wl + half, 4)

    def n(self, key: str, wl: Optional[float] = None) -> float:
        """Real index at wl (default: the design wavelength); for a crystal the largest of
        its axes (see dispersion_mapping.core.n_of)."""
        from tarang.waveguide.dispersion_mapping.core import n_of
        wl = wl or self.cfg.run.wavelength_um
        return n_of(self.medium(key), wl)

    def stack_args(self) -> list[str]:
        m, s = self.cfg.materials, self.cfg.stack
        from tarang.design.config import profile_of
        from tarang.waveguide.dispersion_mapping.profile import as_args
        return ["--core", self.key(m.core), "--substrate", self.key(m.box),
                "--cladding", self.key(m.cladding),
                "--box", s.box_height_um, "--cladding-height", s.cladding_height_um,
                *(["--snap", "--snap-sides", self.snap_sides] if self.cfg.cross_section.snap_grid
                  else []),
                *as_args(profile_of(self.cfg))]          # [] for a plain strip

    @property
    def snap_sides(self) -> int:
        """1 or 2 (cross_section.snap_sides; see dispersion_mapping.snapping)."""
        return int(getattr(self.cfg.cross_section, "snap_sides", 1) or 1)

    def cloud_limit(self):
        """Context manager: cap every cloud run at run.max_cost_per_run."""
        return _EnvVar("TARANG_MAX_COST", str(self.cfg.run.max_cost_per_run))

    def cloud_progress(self, label: str, total: int):
        """Context manager printing one line per cloud run of this stage:
        '[3/8] gap 0.6 um: running on the cloud (estimate 0.49 FC) ... done in 2 min 05 s'."""
        from tarang.utilities.cloud_run import progress_listener
        from tarang.design.visuals import fmt_minutes
        count = {"n": 0}
        seen: set = set()
        ui = self.ui

        def show(event: str, info: dict) -> None:
            name = info.get("name", "")
            if event == "cached":
                # a run loaded again (e.g. for its field map) is counted once
                tag = info.get("fingerprint") or name
                if tag in seen:
                    return
                seen.add(tag)
                count["n"] += 1
                ui.say(f"  [{count['n']}/{total}] {label}: {name} - already computed, loaded")
            elif event == "running":
                ui.say(f"  [{count['n'] + 1}/{total}] {label}: {name} - running on the cloud "
                       f"(estimate {info.get('cost', 0):.3f} FC) ...")
                if info.get("url"):
                    ui.say(f"      Tidy3D: {info['url']}")
            elif event == "submitted":                    # one task of a batch
                key = info.get("key") or ""
                label_ = f"{key} ({name})" if key and key not in name else name
                ui.say(f"      {label_}: {info.get('url', '')}")
            elif event == "reattached":
                ui.say(f"  {label}: {name} was submitted before the last stop and is "
                       f"{info.get('status', 'running')} on Tidy3D; following it (no new charge)")
                if info.get("url"):
                    ui.say(f"      Tidy3D: {info['url']}")
            elif event == "done":
                if info.get("fingerprint"):
                    seen.add(info["fingerprint"])
                count["n"] += 1
                ui.say(f"      done in {fmt_minutes(info.get('seconds', 0))}")
        return progress_listener(show)

    def sim_pictures(self, jobs: dict, z: Optional[float] = None) -> int:
        """A picture of each simulation's geometry in figures/sims/, named like its cloud
        folder (readable name + fingerprint), so every run and its Tidy3D link can be
        checked by eye. ``jobs``: {label: (simulation, readable name)}. Existing pictures
        are kept. Returns the number drawn."""
        from tarang.design import visuals
        from tarang.utilities.cloud_run import cache_paths
        if not self.cfg.run.sim_pictures:
            return 0
        folder = self.out / "figures" / "sims"
        n = 0
        for label, (sim, readable) in jobs.items():
            d, _ = cache_paths(folder, readable, sim)
            path = d.with_suffix(".png")
            if path.exists():
                continue
            try:                                     # one line for all, not one per picture
                visuals.sim_picture(sim, path, f"{label}: {d.name}", z)
                n += 1
            except Exception as err:                 # noqa: BLE001 (a picture never stops a run)
                self.ui.say(f"  (picture of {readable} not drawn: {type(err).__name__}: {err})")
        if n:
            self.ui.say(f"  geometry of {n} simulation(s): {folder}")
        return n

    def account_ok(self, cost: Optional[float]) -> bool:
        """False (with the reason) if the Tidy3D account cannot pay for ``cost``:
        FlexCredits expired, or fewer left than the estimate. True if fine or unknown."""
        from tarang.utilities.cloud_run import account_status
        acc = account_status()
        if acc is None:
            return True
        if acc["expired"]:
            when = acc["expires"].strftime("%Y-%m-%d") if acc["expires"] else "?"
            self.ui.say(f"  Your FlexCredits expired on {when}, so Tidy3D will refuse to start "
                        "runs. Renew them (or switch account with `tidy3d configure`) and run "
                        "this command again; nothing was run.")
            return False
        if cost is not None and acc["credit"] is not None and acc["credit"] < cost:
            self.ui.say(f"  The account has {acc['credit']:.2f} FlexCredits, less than the "
                        f"estimate ({cost:.2f}); nothing was run.")
            return False
        return True


class _EnvVar:
    def __init__(self, name, value):
        self.name, self.value, self.old = name, value, None

    def __enter__(self):
        self.old = os.environ.get(self.name)
        os.environ[self.name] = self.value

    def __exit__(self, *exc):
        if self.old is None:
            os.environ.pop(self.name, None)
        else:
            os.environ[self.name] = self.old


def _noise(line: str) -> bool:
    """Tidy3D chatter that is not useful in the design log."""
    keys = ("Best weighted RMS", "passivity", "AdvancedFastFitterParam", "consider increasing",
            "subpixel", "tidy3d-extras", "use_local_subpixel", "tidy3d.plugins.mode.web",
            "decay at the plane", "WARNING: ")
    return any(k in line for k in keys)


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    return str(o)


def _grid(lo: float, hi: float, step: float) -> list[float]:
    n = int(round((hi - lo) / step)) + 1
    return [round(lo + i * step, 4) for i in range(n)]


def _step(x: float) -> float:
    """A round step close to x (0.01, 0.02, 0.025, 0.05, 0.1, ...)."""
    mags = [m * 10 ** e for e in range(-3, 1) for m in (1, 2, 2.5, 5)]
    return min(mags, key=lambda m: abs(math.log(m / x)))


def _read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rows = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    return [r for r in rows if "error" not in r]


def _n2(cfg) -> float:
    """Kerr index of the core: your value, else the core material's published one; a
    SettingsError naming the setting when neither exists (never another material's)."""
    from tarang.design.assumptions import n2
    return n2(cfg)


def _losses(cfg) -> tuple[float, float]:
    """Scattering and absorption loss (dB/cm): your values, else the loss preset's."""
    from tarang.design.assumptions import preset
    pre = preset(cfg.ring.loss_preset)
    scat = cfg.ring.scattering_loss_db_cm
    absl = cfg.ring.absorption_loss_db_cm
    return (pre["scattering_db_cm"] if scat is None else float(scat),
            pre["absorption_db_cm"] if absl is None else float(absl))


def measured_loss(cfg, n_group: float, wavelength_um: float, bend_db_cm: float = 0.0):
    """Your measured loss as a straight-waveguide loss (dB/cm), or None when none is given.

    A measured intrinsic Q holds every loss of the ring, the bend's included:
    alpha = 2 pi n_g / (lambda Q_i), and the straight part is alpha minus the bend loss.
    A cutback loss is the straight-waveguide loss itself."""
    m = cfg.measured
    src = str(m.source).strip() or "your measurement"
    if m.q_intrinsic is not None:
        total = physics.loss_from_q(float(m.q_intrinsic), n_group, wavelength_um)
        return dict(what=f"measured Q_i = {float(m.q_intrinsic):.3g}", source=src,
                    straight_db_cm=max(total - bend_db_cm, 0.0), q_intrinsic=float(m.q_intrinsic))
    if m.propagation_loss_db_cm is not None:
        return dict(what=f"measured propagation loss {float(m.propagation_loss_db_cm):g} dB/cm",
                    source=src, straight_db_cm=float(m.propagation_loss_db_cm))
    return None


def _wavelength_ok(v) -> str:
    try:
        return "" if 0.2 < float(v) < 20 else "wavelength must be in um, e.g. 1.55"
    except (TypeError, ValueError):
        return "wavelength must be a number in um, e.g. 1.55"


#: where the dispersion-engineering figures go (their tables go to tables/; the raw solver
#: data stays in results/, which makes a repeated solve free)
MAP_DIR = "figures/2_dispersion_map"
CONV_DIR = "figures/2_mesh_convergence"
FIN_DIR = "figures/2_finalists"
CAND_DIR = "figures/2_candidates"
PROFILE_DIR = "figures/3_dispersion_profile"


def _to_tables(ctx: Context, folder: Path, names: dict) -> None:
    """Move the tables a tool wrote among its figures into tables/ ({file: new name})."""
    for src, dst in names.items():
        p = Path(folder) / src
        if p.exists():
            os.replace(p, ctx.path("tables", dst))


def _hw(token: str) -> tuple[float, float]:
    h, w = (round(float(v), 4) for v in str(token).lower().replace("×", "x").split("x"))
    return h, w


def compare_radius(cfg, ng: float) -> float:
    """The bend radius a candidate is judged at: the ring radius for the FSR target (or the one
    set), or for test waveguides the spiral radius (set, or 20 µm scaled with the wavelength)."""
    if str(getattr(cfg.run, "goal", "comb_ring")) == "loss_test":
        r = cfg.waveguides.bend_radius_um
        return float(r) if r else round(20.0 * cfg.run.wavelength_um / 1.55, 1)
    if cfg.ring.radius_um:
        return float(cfg.ring.radius_um)
    return physics.round_to(physics.radius_for_fsr(cfg.ring.fsr_ghz, ng), 0.5)


def _read_csv(path: Path) -> list[dict]:
    if not Path(path).exists():
        return []
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def pump_mode(cfg) -> str:
    """'TE00' or 'TM00': the mode the design is for (cross_section.pump_mode)."""
    from tarang.waveguide.dispersion_mapping.core import pol_of
    return "TE00" if pol_of(cfg.cross_section.pump_mode) == "TE" else "TM00"


def pump_fields(cfg) -> dict:
    """The solver-record fields of the pump mode (core.PUMP_FIELDS)."""
    from tarang.waveguide.dispersion_mapping.core import PUMP_FIELDS
    return PUMP_FIELDS[pump_mode(cfg)[:2]]


def other_split(r: dict, mode: str) -> float:
    """Index distance of the pump mode to the nearest mode of the other polarisation:
    |n_TE0 - n_TM0| for TE00; for TM00 the nearest guided TE mode (TM00 sits between the
    TE modes of a wide guide, and hybridises where it crosses one)."""
    if not r.get("neff_TM") or not r.get("neff_TE"):
        return 0.0
    if mode == "TE00":
        return abs(r["neff_TE"][0] - r["neff_TM"][0])
    te = [n for n in r["neff_TE"] if n > r.get("n_cut", 0)] or r["neff_TE"][:1]
    return min(abs(n - r["neff_TM"][0]) for n in te)


def compare_candidates(ctx: Context, points: list, dW: float, dH: float, ng: float) -> dict:
    """Candidates side by side before the choice (local, free): each at the check mesh with its
    tolerance box, TE/TM split and second-mode margin, in a bend, its mode profiles and its D
    over the band (and D_int for a ring)."""
    cfg, ui = ctx.cfg, ctx.ui
    wl, dsteps = cfg.run.wavelength_um, int(cfg.cross_section.decision_steps)
    pts = ",".join(f"{h:g}x{w:g}" for h, w in points)
    R = compare_radius(cfg, ng)
    ui.say(f"\nComparing {len(points)} candidates ({pts}) at {dsteps} steps/λ, each with its "
           f"tolerance box, in a bend of R = {R:g} µm and over the band (local, free; a few "
           "minutes each)...")
    straight = ctx.path("results", f"candidates_{dsteps}steps.jsonl")
    bend = ctx.path("results", f"candidates_{dsteps}steps_R{R:g}um.jsonl")
    rel = lambda p: p.relative_to(ctx.out)                       # noqa: E731
    ctx.tool("sweep", "--points", pts, "--tol", f"{dW},{dH}", "--wl", wl, "--steps", dsteps,
             "--workers", cfg.run.workers, "--out", rel(straight), *ctx.stack_args())
    ctx.tool("sweep", "--points", pts, "--wl", wl, "--steps", dsteps, "--bend-radius", R,
             "--workers", cfg.run.workers, "--out", rel(bend), *ctx.stack_args())
    scat, absl = _losses(cfg)
    ctx.tool("report", "--straight", rel(straight), "--bends", rel(bend), "--finalists", pts,
             "--tol", f"{dW},{dH}", "--alpha-scat", scat, "--alpha-abs", absl,
             "--n2", _n2(cfg), "--out", CAND_DIR, "--overwrite",
             "--pump", pump_mode(cfg))
    lo, hi = ctx.band
    ctx.tool("broadband", "--points", pts, "--wl-min", lo, "--wl-max", hi, "--pump", wl,
             "--steps", dsteps, "--radius", R, "--data", "results/candidates_broadband.jsonl",
             "--plots-dir", f"{CAND_DIR}/profiles", "--overwrite", "--pump-mode", pump_mode(cfg),
             "--n2", _n2(cfg), *ctx.stack_args())
    cand_dir = ctx.out / CAND_DIR
    _to_tables(ctx, cand_dir, {"finalists.csv": "candidates_compared.csv",
                               "finalists_bend.csv": "candidates_bend.csv"})
    _to_tables(ctx, cand_dir / "profiles", {"profiles_summary.csv": "candidates_profiles.csv"})
    for h, w in points:
        fig_mode_profiles(ctx, h, w, cand_dir / f"modes_H{h * 1e3:.0f}_W{w * 1e3:.0f}.png")
    straight_rows = {r["name"]: r for r in _read_csv(ctx.out / "tables" / "candidates_compared.csv")}
    bend_rows = {r["name"]: r for r in _read_csv(ctx.out / "tables" / "candidates_bend.csv")}
    prof_rows = {r["geometry"].split(" ")[0].replace("×", "x"): r
                 for r in _read_csv(ctx.out / "tables" / "candidates_profiles.csv")
                 if r.get("mode", "TE00") == pump_mode(cfg)}
    m1 = "TE1" if pump_mode(cfg) == "TE00" else "TM1"           # the pump's second-order mode
    rows = []
    for h, w in points:
        name = f"{h * 1e3:.0f}x{w * 1e3:.0f}"
        s_, b_, p_ = straight_rows.get(name, {}), bend_rows.get(name, {}), prof_rows.get(name, {})
        rnd = lambda v, n: None if v is None else round(v, n)        # noqa: E731
        bl = _num(b_.get("bend_loss_dB_cm"))
        rows.append(dict(H_um=h, W_um=w, D=rnd(_num(s_.get("D")), 1),
                         D_min_tol=rnd(_num(s_.get("D_min_tol")), 1),
                         D_max_tol=rnd(_num(s_.get("D_max_tol")), 1), n_g=rnd(_num(s_.get("ng")), 4),
                         TE_TM_split=rnd(_num(s_.get("dn_TE_TM")), 4),
                         **{f"{m1}_margin": rnd(_num(s_.get("pump1_margin", s_.get("TE1_margin"))), 4)},
                         tolerance_box_target=str(s_.get("all_neighbours_target")).lower() == "true",
                         bend_R_um=R, bend_loss_db_cm=None if bl is None else float(f"{bl:.2g}"),
                         D_bend=rnd(_num(b_.get("D_bend")), 1), D2_2pi_MHz=_num(p_.get("D2_2pi_MHz")),
                         ZDWs_nm=p_.get("ZDWs_nm")))
        r_ = rows[-1]
        ui.say(f"  {name} nm: D = {r_['D']} ps/(nm·km) (tolerance box {r_['D_min_tol']} to "
               f"{r_['D_max_tol']}{'' if r_['tolerance_box_target'] else ', NOT all target'}), "
               f"n_g {r_['n_g']}, TE-TM {r_['TE_TM_split']}, bend loss at {R:g} µm "
               f"{r_['bend_loss_db_cm']} dB/cm, D2/2π {r_['D2_2pi_MHz']} MHz")
    for f in ("finalists_comparison.png", "bend_dispersion.png"):
        if (cand_dir / f).exists():
            ui.figure(cand_dir / f)
    return dict(points=[[h, w] for h, w in points], radius_um=R, steps=dsteps, rows=rows,
                folder=str(cand_dir))


def _in_range(dotted: str):
    """A form check: the value lies in the setting's plausible range (config.RANGES_UM)."""
    from tarang.design.config import range_problem
    return lambda v: range_problem(dotted, v)


def _profile_check(key: str):
    """A form check of one cross-section profile setting: its value must be >= 0, the
    slab thinner than the film, the recess shallower than the BOX (the checks that need a
    core width run with each cross-section)."""
    def check(v) -> str:
        if v in (None, ""):
            return ""
        try:
            x = float(v)
        except (TypeError, ValueError):
            return "a number in um"
        if x < 0:
            return "must be >= 0"
        return ""
    return check


def _profile_settings(ctx) -> None:
    """Stop with a clear message on a profile that cannot be built at all, and say which
    profile the cross-sections carry."""
    from tarang.design.config import SettingsError, profile_of
    p = profile_of(ctx.cfg)
    if p.is_default:
        return
    film = ctx.cfg.stack.core_height_um or 1e9
    try:
        p.check(width_bottom=1e9, height=film, box=float(ctx.cfg.stack.box_height_um))
    except ValueError as e:
        raise SettingsError(f"[stack] cross-section profile: {e}") from None
    ctx.ui.say(f"Cross-section profile: {p.label()}. Every local mode solve of this design "
               "uses it; the 3D cloud simulations (ring, gap, gratings) still use the plain "
               "strip in this version.")


def _stack_preview(ctx, H_fixed, heights, widths) -> None:
    """The stack, drawn from the simulation the mode solver gets, before any solve: at the
    fixed film (or the middle of the mapped heights) and the middle of the mapped widths."""
    from tarang.design import stack
    given = ctx.cfg.cross_section.height_um and ctx.cfg.cross_section.width_um
    H = float(ctx.cfg.cross_section.height_um if given else
              (H_fixed or sorted(heights)[len(heights) // 2]))
    W = float(ctx.cfg.cross_section.width_um if given else sorted(widths)[len(widths) // 2])
    note = "" if given else "a representative core of the map"
    try:
        stack.preview(ctx, H, W, ctx.path("figures", "2_stack.png"), note=note)
    except ValueError as e:                     # a profile this core cannot take
        from tarang.design.config import SettingsError
        raise SettingsError(f"[stack] cross-section profile at {H:g} x {W:g} um: {e}") from None


#: index contrast the default ranges were set for (Si3N4 on SiO2); a core whose contrast is
#: well above it (scale < 0.85: GaP, AlGaAs, Si) gets ranges shrunk with its scale
_RANGE_SCALE_KEEP = 0.85


def _range_scale(cfg) -> float:
    """Size scale of the default map and gap ranges: sqrt(2^2 - n_box^2) /
    sqrt(n_core^2 - n_box^2) at the design wavelength (guided modes of a higher-contrast core
    are smaller in that ratio). 1.0 unless it is below 0.85, so Si3N4 and Ta2O5 keep the
    ranges of earlier versions."""
    from tarang.media.materials import table_index
    wl = cfg.run.wavelength_um
    nc, nb = table_index(cfg.materials.core, wl), table_index(cfg.materials.box, wl)
    if not nc or not nb or nc <= nb or 2.0 <= nb:
        return 1.0
    s = math.sqrt(2.0 ** 2 - nb ** 2) / math.sqrt(nc ** 2 - nb ** 2)
    return s if s < _RANGE_SCALE_KEEP else 1.0


def _heights_default(cfg) -> list:
    wl, H, dH = cfg.run.wavelength_um, cfg.stack.core_height_um, cfg.cross_section.tolerance_height_um
    if H:
        return [round(H - dH, 4), round(H, 4), round(H + dH, 4)]
    s = _range_scale(cfg)
    st = _step(0.032 * wl * s)
    return _grid(physics.round_to(0.32 * wl * s, st), physics.round_to(0.58 * wl * s, st), st)


def _widths_default(cfg) -> list:
    wl, s = cfg.run.wavelength_um, _range_scale(cfg)
    st = _step(0.065 * wl * s)
    return _grid(physics.round_to(0.39 * wl * s, st), physics.round_to(1.16 * wl * s, st), st)


def _gaps_default(cfg) -> list:
    wl, s = cfg.run.wavelength_um, _range_scale(cfg)
    st = _step(0.065 * wl * s)
    return _grid(physics.round_to(0.19 * wl * s, st), physics.round_to(0.52 * wl * s, st), st)


def _crystals_in(cfg) -> list[str]:
    from tarang.design.config import crystals_in
    return crystals_in(cfg)


def _material_ok(key: str) -> str:
    """'' if key is a known material, a CSV file that exists, or air."""
    from tarang.media.medium_helper import _media_database
    k = str(key).strip()
    if k.lower() in {"air", "none"}:
        return ""
    if k.lower().endswith(".csv"):
        return "" if Path(k).expanduser().exists() else f"file {k} not found"
    return "" if k.lower() in _media_database() else (
        f"unknown material {k!r}; use a key from tarang/media/media.json or a .csv path")


# ============================================================================== stages
def stage_materials(ctx: Context) -> dict:
    cfg, ui = ctx.cfg, ctx.ui
    handle_ok = lambda v: "" if str(v).lower() == "none" else _material_ok(v)  # noqa: E731
    ui.form(cfg, "Materials", [
        dict(section="run", key="wavelength_um", check=_wavelength_ok),
        dict(section="run", key="band_um", default=lambda c: round(0.13 * c.run.wavelength_um, 3)),
        dict(section="materials", key="core", check=_material_ok),
        dict(section="materials", key="box", check=_material_ok),
        dict(section="materials", key="cladding", check=_material_ok),
        dict(section="materials", key="handle", check=handle_ok),
        dict(section="stack", key="crystal_cut", show=lambda c: bool(_crystals_in(c)),
             default=lambda c: "z")])
    wl = ui.value(cfg, "run", "wavelength_um", check=_wavelength_ok)
    ui.value(cfg, "run", "band_um", default=round(0.13 * wl, 3))
    for key in ("core", "box", "cladding"):
        ui.value(cfg, "materials", key, check=_material_ok)
    ui.value(cfg, "materials", "handle", check=lambda v: "" if str(v).lower() == "none"
             else _material_ok(v))

    from tarang.media.medium_helper import _material_path
    lo, hi = ctx.band
    rows, curves = [], {}
    wls = np.linspace(lo, hi, 201)
    for role in ("core", "box", "cladding", "handle"):
        key = getattr(cfg.materials, role)
        if str(key).lower() in {"air", "none"}:
            rows.append(dict(role=role, material=key, data_range="-", n_at_wl=1.0 if
                             str(key).lower() == "air" else None, covers_band="yes"))
            continue
        from tarang.media import crystal
        if crystal.is_crystal(key):
            # a uniaxial crystal: one row and one curve per axis (o, e), each fitted alone
            from tarang.media import get_medium
            from tarang.waveguide.dispersion_mapping.core import n_of
            for ax in ("o", "e"):
                path = _material_path(key, ax)
                data = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")
                dmin, dmax = float(np.nanmin(data["wl"])), float(np.nanmax(data["wl"]))
                med = get_medium(str(path), wl_range=ctx.band)
                nk = med.nk_model(C_UM / wls)
                curves[f"{role}_{ax}"] = (f"{crystal.base(key)} ({ax})", np.real(nk[0]),
                                          np.real(nk[1]))
                rows.append(dict(role=f"{role} ({ax})", material=ctx.key(key),
                                 data_range=f"{dmin:.3f}-{dmax:.3f}",
                                 n_at_wl=round(n_of(med, wl), 5),
                                 covers_band="yes" if dmin <= lo and hi <= dmax
                                 else "NO (extrapolated)"))
            continue
        path = _material_path(key)
        data = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")
        dmin, dmax = float(np.nanmin(data["wl"])), float(np.nanmax(data["wl"]))
        med = ctx.medium(key)
        nk = med.nk_model(C_UM / wls)
        curves[role] = (key, np.real(nk[0]), np.real(nk[1]))
        rows.append(dict(role=role, material=key, data_range=f"{dmin:.3f}-{dmax:.3f}",
                         n_at_wl=round(ctx.n(key), 5),
                         covers_band="yes" if dmin <= lo and hi <= dmax else "NO (extrapolated)"))
    ui.say(f"Band fitted: {lo}-{hi} um around {wl} um")
    ui.table(rows)
    if any(r["covers_band"].startswith("NO") for r in rows):
        ui.say("  Warning: a material's data do not cover the whole band; its index there is "
               "an extrapolation. Choose another dataset or a narrower band.")

    table = ctx.path("tables", "materials_nk.csv")
    with open(table, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        header = ["wavelength_um"]
        for role, (key, _, _) in curves.items():
            header += [f"n_{role}", f"k_{role}"]
        w.writerow(header)
        for i, x in enumerate(wls):
            row = [round(float(x), 6)]
            for _, n, k in curves.values():
                row += [round(float(n[i]), 8), round(float(k[i]), 10)]
            w.writerow(row)
    fig = _plot_materials(ctx, wls, curves)
    ui.figure(fig)
    ui.say(f"  table : {table}")
    from tarang.design import material_checks
    n_at = {r["role"]: r["n_at_wl"] for r in rows if r["n_at_wl"] is not None}
    from tarang.media import crystal
    for role in ("core", "box", "cladding"):            # a crystal: its largest axis
        if crystal.is_crystal(getattr(cfg.materials, role)):
            n_at[role] = round(ctx.n(getattr(cfg.materials, role)), 5)
    findings = material_checks.run_checks(cfg, (lo, hi), n_at)
    shown = [f for f in findings if f["level"] != "ok"]
    if shown:
        ui.say("Material checks:")
        for f in shown:
            ui.say(f"  {f['level'].upper()} ({f['check']}, {f['material']}): {f['message']}")
    else:
        ui.say("Material checks: nothing to report.")
    checks_csv = material_checks.write_csv(findings, ctx.path("tables", "materials_checks.csv"))
    return dict(band=[lo, hi], materials=rows, table=str(table), figure=str(fig),
                checks=findings, checks_table=str(checks_csv))


def _plot_materials(ctx, wls, curves) -> Path:
    from tarang.design import visuals
    plt = visuals._plt()
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for role, (key, n, _) in curves.items():
        ax.plot(wls, n, lw=2, label=f"{role}: {Path(str(key)).stem}")
    ax.axvline(ctx.cfg.run.wavelength_um, color="0.5", ls=":")
    ax.set_xlabel("Wavelength (µm)")
    ax.set_ylabel("Refractive index n (fitted)")
    ax.grid(alpha=0.3)
    ax.legend()
    from tarang.design import visuals
    return visuals._save(fig, ctx.path("figures", "1_materials.png"))


def stage_cross_section(ctx: Context) -> dict:
    cfg, ui = ctx.cfg, ctx.ui
    wl = cfg.run.wavelength_um
    clad_not_air = str(cfg.materials.cladding).lower() != "air"
    ui.form(cfg, "Cross-section map", [
        dict(section="stack", key="core_height_um", check=_in_range("stack.core_height_um")),
        dict(section="stack", key="box_height_um", check=_in_range("stack.box_height_um")),
        dict(section="stack", key="cladding_height_um", show=clad_not_air),
        dict(section="stack", key="slab_um", check=_profile_check("slab_um")),
        dict(section="stack", key="slab_width_um", show=lambda c: bool(c.stack.slab_um),
             check=_profile_check("slab_width_um")),
        dict(section="stack", key="box_recess_um", check=_profile_check("box_recess_um")),
        dict(section="stack", key="box_undercut_um", show=lambda c: bool(c.stack.box_recess_um),
             check=_profile_check("box_undercut_um")),
        dict(section="stack", key="pedestal_material", show=lambda c: bool(c.stack.box_recess_um)),
        dict(section="stack", key="damascene"),
        dict(section="cross_section", key="tolerance_width_um"),
        dict(section="cross_section", key="tolerance_height_um"),
        dict(section="cross_section", key="heights_um", default=_heights_default, cast=parse_list,
             check=_in_range("cross_section.heights_um")),
        dict(section="cross_section", key="widths_um", default=_widths_default, cast=parse_list,
             check=_in_range("cross_section.widths_um")),
        dict(section="cross_section", key="map_steps",
             check=lambda v: "" if v >= 30 else "use at least 30 (50 for maps)"),
        dict(section="run", key="workers")])
    H_fixed = ui.value(cfg, "stack", "core_height_um")
    ui.value(cfg, "stack", "box_height_um")
    if str(cfg.materials.cladding).lower() != "air":
        ui.value(cfg, "stack", "cladding_height_um")
    dW = ui.value(cfg, "cross_section", "tolerance_width_um")
    dH = ui.value(cfg, "cross_section", "tolerance_height_um")
    if H_fixed:
        hdef = [round(H_fixed - dH, 4), round(H_fixed, 4), round(H_fixed + dH, 4)]
    else:
        st = _step(0.032 * wl)
        hdef = _grid(physics.round_to(0.32 * wl, st), physics.round_to(0.58 * wl, st), st)
    st = _step(0.065 * wl)
    wdef = _grid(physics.round_to(0.39 * wl, st), physics.round_to(1.16 * wl, st), st)
    heights = ui.value(cfg, "cross_section", "heights_um", default=hdef, cast=parse_list)
    widths = ui.value(cfg, "cross_section", "widths_um", default=wdef, cast=parse_list)
    steps = ui.value(cfg, "cross_section", "map_steps", check=lambda v: "" if v >= 30 else
                     "use at least 30 (50 for maps)")
    ui.value(cfg, "run", "workers")
    _profile_settings(ctx)
    _stack_preview(ctx, H_fixed, heights, widths)
    loss_test = str(getattr(cfg.run, "goal", "comb_ring")) == "loss_test"
    given_hw = cfg.cross_section.height_um and cfg.cross_section.width_um
    if loss_test and given_hw:
        ui.say(f"Test waveguides of the given cross-section {cfg.cross_section.height_um} × "
               f"{cfg.cross_section.width_um} µm: no map, only its check (single mode, n_g, mesh).")
        return _cross_section_decision(ctx, None, None, [], dW, dH, steps=None)
    n_pts = len(heights) * len(widths)
    ui.say(f"Mapping {len(heights)} heights x {len(widths)} widths = {n_pts} cross-sections "
           f"at {steps} steps/λ (local, free; roughly {max(1, n_pts // cfg.run.workers)} min).")

    grid_file = ctx.path("results", f"map_{steps}steps.jsonl")
    ctx.tool("sweep", "--heights", ",".join(map(str, heights)), "--widths",
             ",".join(map(str, widths)), "--wl", wl, "--steps", steps,
             "--workers", cfg.run.workers, "--out", grid_file.relative_to(ctx.out),
             *ctx.stack_args())
    ctx.tool("maps", "--data", grid_file.relative_to(ctx.out), "--tm", "--overwrite",
             "--plots-dir", MAP_DIR, "--pump", pump_mode(cfg))
    plots = ctx.out / MAP_DIR
    _to_tables(ctx, plots, {"target_geometries.csv": "map_target_geometries.csv"})
    ui.figure(plots / "design_map.png")

    rows = [r for r in _read_jsonl(grid_file)
            if r.get("steps") == steps and abs(r.get("wl0", 1.55) - wl) < 1e-9
            and round(r["H"], 4) in {round(h, 4) for h in heights}
            and round(r["W"], 4) in {round(w, 4) for w in widths}
            and same_snap(r, bool(cfg.cross_section.snap_grid), ctx.snap_sides)]
    ranked = _rank_targets(rows, heights, widths, anomalous=not loss_test, mode=pump_mode(cfg))
    F = pump_fields(cfg)
    pol = pump_mode(cfg)[:2]
    if not ranked:
        ui.say(f"No cross-section in this map is {pol}-" + ("single-mode" if loss_test else
               f"anomalous AND {pol}-single-mode") + " for the pump mode "
               f"{pump_mode(cfg)}. Widen the map "
               "(cross_section.heights_um / widths_um) or change the stack, and rerun.")
        from tarang.design.config import SettingsError
        raise SettingsError(f"No target geometry for {pump_mode(cfg)} in this map: widen it "
                            "(cross_section.heights_um / widths_um), change the stack or the "
                            "pump mode (map 10 shows where TE00 and TM00 are anomalous).")
    ui.say("\nCandidates for " + pump_mode(cfg) + " (" + (f"one guided {pol} mode" if loss_test
                                                          else f"anomalous D, one guided {pol} mode")
           + "), most robust first:")
    ui.table(ranked[:8], ["H_um", "W_um", F["D"], F["ng"], "guided_TE", "guided_TM",
                          "TE_TM_split", "target_neighbours"],
             {F["D"]: ".1f", F["ng"]: ".4f", "TE_TM_split": ".4f"})
    ui.say("  Ranked by how many of the 8 neighbouring map points are also targets, then by "
           "TE_TM_split = |n_eff(TE00) - n_eff(TM00)|: a larger split keeps the TE and TM "
           + ("modes apart (less TE-TM conversion in the spiral bends)." if loss_test else
              "mode families further from crossing (fewer avoided crossings in the comb)."))
    if len(ranked) > 8:
        ui.say(f"  ... and {len(ranked) - 8} more (all {len(ranked)} in the GUI's choice and in "
               "tables/map_target_geometries.csv).")
    best = ranked[0]
    cands = [{k: v for k, v in r.items() if not k.startswith("_")} for r in ranked]
    why = ("most of its 8 neighbouring map points are also targets (robust to fabrication "
           "errors), then the largest TE/TM index split (" + ("TE and TM furthest apart)" if loss_test
                                                              else "fewest mode crossings)"))
    recommend = dict(choices=cands, recommended=dict(height_um=best["H_um"], width_um=best["W_um"]),
                     why=why)
    comparison = None
    if cfg.cross_section.compare and not given_hw:
        pts = [_hw(t) for t in cfg.cross_section.compare]
        ngs = [r[F["ng"]] for r in cands if (round(r["H_um"], 4), round(r["W_um"], 4)) in pts]
        comparison = compare_candidates(ctx, pts, dW, dH, float(np.mean(ngs)) if ngs else best[F["ng"]])
    if cfg.cross_section.stop_after_map and not given_hw:
        ui.say(f"\nMap done. Recommended: {best['H_um']} × {best['W_um']} µm ({why}). Choose one "
               "(cross_section.height_um / width_um) and run this stage again"
               + ("" if comparison else "; to see candidates side by side first, list them in "
                  "cross_section.compare (\"HxW\") and run it again") + ".")
        return dict(skipped=True, awaiting_choice=True, candidates=cands, recommend=recommend,
                    comparison=comparison, map_file=str(grid_file),
                    map_figure=str(plots / "design_map.png"))
    ui.form(cfg, "Chosen cross-section (default: the most robust candidate)", [
        dict(section="cross_section", key="height_um", default=best["H_um"]),
        dict(section="cross_section", key="width_um", default=best["W_um"]),
        dict(section="cross_section", key="decision_steps")])
    H = ui.value(cfg, "cross_section", "height_um", default=best["H_um"])
    W = ui.value(cfg, "cross_section", "width_um", default=best["W_um"])
    res = _cross_section_decision(ctx, H, W, cands, dW, dH, steps=steps, recommend=recommend,
                                  grid_file=grid_file, plots=plots)
    res["comparison"] = comparison
    return res


def _cross_section_decision(ctx, H, W, cands, dW, dH, steps=None, recommend=None,
                            grid_file=None, plots=None) -> dict:
    """The chosen cross-section at the decision mesh: tolerance box, finalist report, mesh
    convergence, figures."""
    cfg, ui = ctx.cfg, ctx.ui
    wl = cfg.run.wavelength_um
    if H is None:
        ui.form(cfg, "Cross-section of the test waveguides", [
            dict(section="cross_section", key="height_um"),
            dict(section="cross_section", key="width_um"),
            dict(section="cross_section", key="decision_steps")])
        H, W = float(cfg.cross_section.height_um), float(cfg.cross_section.width_um)
    dsteps = ui.value(cfg, "cross_section", "decision_steps")
    steps = steps or dsteps
    ui.say(f"\nChecking {H} x {W} um at {dsteps} steps/λ with its fabrication tolerance "
           f"(W ± {dW}, H ± {dH} um)...")
    fin_file = ctx.path("results", f"finalist_{dsteps}steps.jsonl")
    ctx.tool("sweep", "--points", f"{H}x{W}", "--tol", f"{dW},{dH}", "--wl", wl,
             "--steps", dsteps, "--workers", cfg.run.workers,
             "--out", fin_file.relative_to(ctx.out), *ctx.stack_args())
    snap = bool(cfg.cross_section.snap_grid)
    found = [r for r in _read_jsonl(fin_file)
             if abs(r["H"] - H) < 1e-6 and abs(r["W"] - W) < 1e-6 and r["steps"] == dsteps
             and r.get("bend_radius") is None and "error" not in r]
    centre = ([r for r in found if same_snap(r, snap, ctx.snap_sides)] or found)[-1]
    mode, F = pump_mode(cfg), pump_fields(cfg)
    R_b = compare_radius(cfg, centre[F["ng"]])
    bend_file = ctx.path("results", f"finalist_{dsteps}steps_R{R_b:g}um.jsonl")
    ctx.tool("sweep", "--points", f"{H}x{W}", "--wl", wl, "--steps", dsteps, "--bend-radius", R_b,
             "--workers", cfg.run.workers, "--out", bend_file.relative_to(ctx.out), *ctx.stack_args())
    ctx.tool("report", "--straight", fin_file.relative_to(ctx.out), "--bends",
             bend_file.relative_to(ctx.out), "--finalists", f"{H}x{W}",
             "--tol", f"{dW},{dH}", "--alpha-scat", _losses(cfg)[0],
             "--alpha-abs", _losses(cfg)[1], "--n2", _n2(cfg),
             "--out", FIN_DIR, "--overwrite", "--pump", mode)
    _to_tables(ctx, ctx.out / FIN_DIR, {"finalists.csv": "finalists.csv",
                                         "finalists_bend.csv": "finalists_bend.csv"})
    rep = _read_csv(ctx.out / "tables" / "finalists.csv")[0]
    robust = str(rep.get("all_neighbours_target")).lower() == "true"
    ui.say(f"\nCross-section {H*1e3:.0f} x {W*1e3:.0f} nm at {dsteps} steps/λ, pump {mode}: "
           f"D = {centre[F['D']]:.1f} ps/(nm km), n_g = {centre[F['ng']]:.4f}, "
           f"guided TE/TM = {centre['guided_TE']}/{centre['guided_TM']}"
           + (f" (by field: {centre['guided_total']} modes, {', '.join(centre['guided_families'])})"
              if centre.get("guided_families") else "")
           + "; worst-case D within the "
           f"tolerance = {float(rep['D_min_tol']):.1f}; whole tolerance box target: "
           f"{'yes' if robust else 'NO'}")
    if not robust:
        ui.say("  Warning: part of the tolerance box is normal-dispersion or multimode. "
               "Consider another candidate.")

    conv_file = ctx.path("results", "convergence.jsonl")
    meshes = sorted({int(x) for x in (cfg.cross_section.mesh_ladder or [])} | {dsteps})
    snap = bool(cfg.cross_section.snap_grid)
    ctx.tool("convergence", "--points", f"{H}x{W}", "--steps-list", ",".join(map(str, meshes)),
             "--wl", wl, "--workers", cfg.run.workers, "--pump", mode,
             "--data", conv_file.relative_to(ctx.out), "--overwrite", "--plots-dir", CONV_DIR,
             *ctx.stack_args())
    _to_tables(ctx, ctx.out / CONV_DIR, {"convergence_table.csv": "mesh_convergence.csv",
                                         "mesh_band.csv": "mesh_band.csv"})
    every = [r for r in _read_jsonl(conv_file)
             if "error" not in r and abs(r["H"] - H) < 1e-6 and abs(r["W"] - W) < 1e-6
             and r.get("bend_radius") is None]
    this = [r for r in every if same_snap(r, snap, ctx.snap_sides) and r["steps"] in meshes]
    conv = sorted(this if len(this) >= 2 else every, key=lambda r: r["steps"])
    band = ng_band = None
    if len(conv) >= 2:
        from tarang.waveguide.dispersion_mapping.convergence import mesh_band
        change = abs(conv[-1][F["D"]] - conv[-2][F["D"]]) / max(abs(conv[-1][F["D"]]), 1e-9)
        band = mesh_band({r["steps"]: r[F["D"]] for r in conv})
        ng_band = (mesh_band({r["steps"]: r[F["ng"]] for r in conv})
                   if all(r.get(F["ng"]) is not None for r in conv) else None)
        ui.say(f"Mesh check ({len(conv)} meshes, grid "
               + (("snapped to the core edges, two-sided" if ctx.snap_sides == 2 else
                   "snapped to the core edges") if snap else "not snapped to the core edges")
               + "): D = " + ", ".join(f"{r[F['D']]:.1f} ({r['steps']})" for r in conv)
               + f"\n  -> D = {band['value']:.1f} ± {band['band']:.1f} ps/(nm km) (median ± largest "
               "distance)" + (f", n_g = {ng_band['value']:.4f} ± {ng_band['band']:.4f}"
                              if ng_band else ""))
    else:
        change = None
    from tarang.design import visuals
    fig_xs = visuals.safe(ctx, "cross-section", visuals.cross_section, ctx, H, W,
                          ctx.path("figures", "2_cross_section.png"))
    fig_mode_profiles(ctx, H, W)
    return dict(height_um=H, width_um=W, steps=dsteps, D=centre[F["D"]], n_group=centre[F["ng"]],
                pump_mode=mode,
                figure=str(fig_xs) if fig_xs else None, convergence=[
                    dict(steps=r["steps"], D=r[F["D"]]) for r in conv],
                te_tm_split=other_split(centre, mode) if centre.get("neff_TM") else None,
                n_eff=centre[F["neff"]][0], n_cut=centre["n_cut"], guided_TE=centre["guided_TE"],
                guided_total=centre.get("guided_total"),
                guided_families=centre.get("guided_families"),
                core_fraction=centre.get(F["gamma"]),
                guided_TM=centre["guided_TM"], aeff_um2=centre.get(F["aeff"]),
                D_min_tol=float(rep["D_min_tol"]), D_max_tol=float(rep["D_max_tol"]),
                tolerance_box_target=robust, mesh_change=change,
                D_mesh=band["value"] if band else None, D_mesh_band=band["band"] if band else None,
                ng_mesh=ng_band["value"] if ng_band else None,
                ng_mesh_band=ng_band["band"] if ng_band else None, grid_snapped=snap,
                snap_sides=(ctx.snap_sides if snap else 1),
                map_file=str(grid_file) if grid_file else None,
                map_figure=str(plots / "design_map.png") if plots else None,
                candidates=cands, recommend=recommend,
                report=str(ctx.out / FIN_DIR / "report.md"))


# ======================================================== figures shared with the checks stage
def fig_mode_profiles(ctx: Context, H: float, W: float, path: Optional[Path] = None) -> Optional[Path]:
    """TE00 / TM00 field components in the cross-section (free, local mode solver)."""
    from tarang.design import localmodes, visuals
    wl = ctx.cfg.run.wavelength_um

    def draw():
        ms = localmodes.cross_section_modes(ctx, H, W, num_modes=4, group_index=True)
        te, tm = localmodes.te00(ms), localmodes.tm00(ms)
        rows = [("TE00", te)] + ([("TM00", tm)] if tm else [])
        out = Path(path) if path else ctx.path("figures", "2b_mode_profiles.png")
        out.parent.mkdir(parents=True, exist_ok=True)
        return visuals.mode_profiles(rows, H, W, out,
                                     f"Modes of the {H * 1e3:.0f} × {W * 1e3:.0f} nm core at "
                                     f"{wl} µm (cross-section, y across the width)")
    return visuals.safe(ctx, "mode profiles", draw)


def fig_bent_mode(ctx: Context, H: float, W: float, R: float) -> dict:
    """Straight and bent pump mode (TE00 or TM00) side by side; returns the outward shift of
    the bent mode."""
    from tarang.design import localmodes, visuals
    info: dict = {}
    pick = localmodes.te00 if pump_mode(ctx.cfg) == "TE00" else localmodes.tm00
    n_st = 2 if pump_mode(ctx.cfg) == "TE00" else 6

    def draw():
        st = pick(localmodes.cross_section_modes(ctx, H, W, num_modes=n_st))
        bt = pick(localmodes.cross_section_modes(ctx, H, W, bend_radius=R, num_modes=n_st + 2))
        info.update(shift_nm=1e3 * (bt["yc"] - st["yc"]), n_eff_bent=bt["neff"])
        return visuals.bent_mode(st, bt, H, W, R, ctx.path("figures", "3b_bent_mode.png"),
                                 pump_mode(ctx.cfg))
    visuals.safe(ctx, "bent mode", draw)
    return info


def gap_extras(ctx: Context, gap: dict, devices: Optional[dict] = None) -> dict:
    """Coupled-mode check of the gap (local supermodes) and the top-view field map of the
    gap run nearest the critical gap (from its saved data). Returns the check's numbers."""
    from tarang.design import localmodes, visuals
    cfg, ui = ctx.cfg, ctx.ui
    xs, ring = ctx.results("cross_section"), ctx.results("ring")
    H, W, R, wl = xs["height_um"], xs["width_um"], ring["radius_um"], cfg.run.wavelength_um
    g_crit, target, gaps = gap["critical_gap_um"], gap["target_cross_power"], gap["gaps_um"]
    fit = gap.get("fit") or {}
    cmt: dict = {}

    def supermode_check():
        near = sorted(sorted(gaps, key=lambda x: abs(x - g_crit))[:3])
        res = localmodes.coupling_from_supermodes(ctx, H, W, R, near)
        cmt.update(theta0=res["theta0"], gamma_per_um=res["gamma_per_um"], per_gap=res["rows"],
                   critical_gap_um=math.log(res["theta0"] / math.asin(math.sqrt(target)))
                   / res["gamma_per_um"])
        sm = localmodes.coupler_supermodes(ctx, H, W, g_crit)
        th = res["theta0"] * math.exp(-res["gamma_per_um"] * g_crit)
        th_fdtd = fit["theta_0"] * math.exp(-fit["gamma"] * g_crit) if fit else None
        return visuals.supermodes(sm, H, W, ctx.path("figures", "4c_gap_supermodes.png"),
                                  th, th_fdtd)
    visuals.safe(ctx, "gap supermodes", supermode_check)
    if cmt:
        ui.say(f"  Check by coupled-mode theory (local supermodes, free): critical gap "
               f"{cmt['critical_gap_um'] * 1e3:.0f} nm, decay γ = {cmt['gamma_per_um']:.2f} /µm "
               f"(3D FDTD: {g_crit * 1e3:.0f} nm, γ = {fit.get('gamma', float('nan')):.2f} /µm).")
    g_show = min(gaps, key=lambda x: abs(x - g_crit))

    def field_map():
        from tarang.utilities.sweep_helpers import cache_dir as sweep_cache_dir
        d = (devices or {}).get(g_show) or _gap_device(ctx, g_show)
        cache = sweep_cache_dir(Path(gap["folder"]), d)
        if not d.is_cached(cache):                  # a figure never starts a cloud run
            ui.say(f"  (gap field map: no saved results for gap {g_show} µm)")
            return None
        data = d._run_sim(cache)
        return visuals.gap_field_map(data, ctx.path("figures", "4d_gap_field.png"), wl, g_show,
                                     f"|E|² in the middle of the core, gap {g_show} µm "
                                     "(log scale: light entering the ring is visible)")
    visuals.safe(ctx, "gap field map", field_map)
    return cmt


def _gap_device(ctx: Context, gap_um: float):
    """The partial-ring device of a gap with this run's settings (to reload its results)."""
    import warnings as _w
    from tarang.geometries.partial_ring_resonator import get_active_simulation as partial
    cfg = ctx.cfg
    xs, ring = ctx.results("cross_section"), ctx.results("ring")
    clad_is_air = str(cfg.materials.cladding).lower() == "air"
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        return partial(radius=ring["radius_um"], gap=gap_um, wavelength_um=cfg.run.wavelength_um,
                       span_angle_rad=math.radians(cfg.gap.span_angle_deg),
                       wg_width=xs["width_um"], wg_height=xs["height_um"],
                       core_medium=ctx.medium(cfg.materials.core),
                       box_medium=ctx.medium(cfg.materials.box), box_height=cfg.stack.box_height_um,
                       top_cladding_medium=None if clad_is_air else ctx.medium(cfg.materials.cladding),
                       top_cladding_height=0.0 if clad_is_air else cfg.stack.cladding_height_um,
                       fine_steps_per_wvl=cfg.gap.fine_steps, coarse_steps_per_wvl=cfg.gap.coarse_steps,
                       **gap_builder_options(cfg, ctx.medium))


def _rank_targets(rows, heights, widths, anomalous: bool = True, mode: str = "TE00") -> list[dict]:
    """TARGET points of the pump mode (its D >= 0 when ``anomalous``, one guided mode of its
    polarisation) ranked by how many of their 8 neighbours are also TARGET (a neighbour
    outside the map counts as unknown, not as TARGET), then by the index split to the
    nearest mode of the other polarisation (larger = further from a TE/TM crossing)."""
    from tarang.waveguide.dispersion_mapping.core import PUMP_FIELDS
    F = PUMP_FIELDS[mode[:2]]

    def is_target(r):
        return (r is not None and (r[F["D"]] >= 0 or not anomalous) and r[F["guided"]] == 1)
    by = {(round(r["H"], 4), round(r["W"], 4)): r for r in rows}
    hs, ws = sorted({round(h, 4) for h in heights}), sorted({round(w, 4) for w in widths})
    out = []
    for (h, w), r in by.items():
        if not is_target(r):
            continue
        i, j = hs.index(h), ws.index(w)
        nb = [by.get((hs[a], ws[b])) for a in (i - 1, i, i + 1) for b in (j - 1, j, j + 1)
              if (a, b) != (i, j) and 0 <= a < len(hs) and 0 <= b < len(ws)]
        split = other_split(r, mode)
        out.append(dict(H_um=h, W_um=w, **{F["D"]: r[F["D"]], F["ng"]: r[F["ng"]]},
                        guided_TE=r["guided_TE"], guided_TM=r["guided_TM"],
                        TE_TM_split=split,
                        target_neighbours=f"{sum(map(is_target, nb))}/8",
                        _score=(sum(map(is_target, nb)), split)))
    out.sort(key=lambda r: r["_score"], reverse=True)
    for r in out:
        r.pop("_score")
    return out


def stage_ring(ctx: Context) -> dict:
    cfg, ui = ctx.cfg, ctx.ui
    xs = ctx.results("cross_section")
    H, W, ng, wl = xs["height_um"], xs["width_um"], xs["n_group"], cfg.run.wavelength_um
    from tarang.design import assumptions
    if "ring.loss_preset" not in cfg.given or ui.review:
        ui.say("Loss presets (values from publications; your own measured values can replace "
               "them below):")
        ui.table([dict(preset=k, scattering_dB_cm=v["scattering_db_cm"],
                       absorption_dB_cm=v["absorption_db_cm"], source=v["source"])
                  for k, v in assumptions.LOSS_PRESETS.items()])
    ui.say(f"n_g = {ng:.4f}: R = c / (2π n_g FSR) gives the radius for the FSR target.")
    pre_of = lambda c: assumptions.preset(c.ring.loss_preset)  # noqa: E731
    ui.form(cfg, "Ring", [
        dict(section="ring", key="fsr_ghz"),
        dict(section="ring", key="radius_um", default=lambda c: physics.round_to(
            physics.radius_for_fsr(c.ring.fsr_ghz, ng), 0.5)),
        dict(section="ring", key="loss_preset",
             check=lambda v: "" if str(v).lower() in assumptions.LOSS_PRESETS else
             "choose one of " + ", ".join(assumptions.LOSS_PRESETS)),
        dict(section="ring", key="scattering_loss_db_cm",
             default=lambda c: pre_of(c)["scattering_db_cm"]),
        dict(section="ring", key="absorption_loss_db_cm",
             default=lambda c: pre_of(c)["absorption_db_cm"]),
        dict(section="ring", key="bend_check")])
    fsr = ui.value(cfg, "ring", "fsr_ghz")
    R0 = physics.round_to(physics.radius_for_fsr(fsr, ng), 0.5)
    ui.say(f"n_g = {ng:.4f} -> R = {physics.radius_for_fsr(fsr, ng):.2f} um for {fsr:g} GHz "
           f"(rounded to {R0} um)")
    R = ui.value(cfg, "ring", "radius_um", default=R0)
    name = ui.value(cfg, "ring", "loss_preset",
                    check=lambda v: "" if str(v).lower() in assumptions.LOSS_PRESETS else
                    "choose one of " + ", ".join(assumptions.LOSS_PRESETS))
    pre = assumptions.preset(name)
    scat = ui.value(cfg, "ring", "scattering_loss_db_cm", default=pre["scattering_db_cm"])
    absl = ui.value(cfg, "ring", "absorption_loss_db_cm", default=pre["absorption_db_cm"])
    ui.say(f"  scattering {scat} dB/cm ({assumptions.loss_source(cfg, 'scattering')})")
    ui.say(f"  absorption {absl} dB/cm ({assumptions.loss_source(cfg, 'absorption')})")
    bend_loss = 0.0
    if ui.value(cfg, "ring", "bend_check"):
        # the bent TE00 picked by its overlap with the straight one, in a domain reaching past
        # the radiation caustic (see tarang.design.waveguides.bend_loss_db_cm)
        from tarang.design.waveguides import FLOOR_DB_CM, bend_loss_db_cm
        try:
            b = bend_loss_db_cm(ctx, H, W, R)
        except Exception as err:                                  # noqa: BLE001
            ui.say(f"  (bend loss not computed: {type(err).__name__}: {err})")
            b = 0.0
        if b is None:
            ui.say(f"Warning: no bound TE00 mode at R = {R} µm: the light radiates out of the bend. "
                   "Use a larger radius (a lower FSR) or a wider / thicker waveguide.")
            b = 0.0
        bend_loss = float(b)
        ui.say(f"Bend loss of TE00 at R = {R} um (local bent-mode solve): "
               + (f"< {FLOOR_DB_CM:g} dB/cm (below the solver's resolution)" if bend_loss < FLOOR_DB_CM
                  else f"{bend_loss:.3g} dB/cm"))
    bent_info = fig_bent_mode(ctx, H, W, R)
    total = scat + absl + bend_loss
    measured = measured_loss(cfg, ng, wl, bend_loss)
    if measured:                        # your measurement replaces the assumed losses
        straight = measured["straight_db_cm"]
        absl = min(float(absl), straight)
        scat = round(straight - absl, 4)
        total = straight + bend_loss
        ui.say(f"  {measured['what']} ({measured['source']}) replaces the assumed losses: "
               f"straight-waveguide loss {straight:.3g} dB/cm (absorption {absl} kept, the rest "
               "counted as scattering)")
    qi = physics.q_intrinsic(total, ng, wl)
    fsr_r = physics.fsr_ghz(R, ng)

    lo, hi = ctx.band
    bb_file = ctx.path("results", "broadband.jsonl")
    ctx.tool("broadband", "--points", f"{H}x{W}", "--wl-min", lo, "--wl-max", hi,
             "--pump", wl, "--steps", cfg.cross_section.decision_steps, "--radius", R,
             "--n2", _n2(cfg), "--pump-mode", pump_mode(cfg),
             "--data", bb_file.relative_to(ctx.out), "--overwrite", "--plots-dir", PROFILE_DIR,
             *ctx.stack_args())
    _to_tables(ctx, ctx.out / PROFILE_DIR, {"profiles_summary.csv": "dispersion_profiles.csv"})
    prof = [r for r in _read_csv(ctx.out / "tables" / "dispersion_profiles.csv")
            if r["geometry"].startswith(f"{H*1e3:.0f}×{W*1e3:.0f}")
            and r.get("mode", "TE00") == pump_mode(cfg)]
    prof = prof[-1] if prof else {}
    fig = ctx.out / PROFILE_DIR / (f"profile_H{H*1e3:.0f}_W{W*1e3:.0f}"
                                   + ("" if pump_mode(cfg) == "TE00" else "_TM00") + ".png")
    from tarang.design.waveguides import FLOOR_DB_CM as _floor
    bend_txt = f"< {_floor:g}" if bend_loss < _floor else f"{bend_loss:.2g}"
    ui.say(f"\nRing R = {R} um: FSR = {fsr_r:.1f} GHz, total loss {total:.3g} dB/cm "
           f"(scattering {scat}, absorption {absl}, bend {bend_txt}) -> Q_int = {qi:.3g}; "
           f"D2/2π = {prof.get('D2_2pi_MHz', '?')} MHz, zero-dispersion wavelengths: "
           f"{prof.get('ZDWs_nm', '?')}")
    ui.figure(fig)
    xs_res = (ctx.state.get("stages", {}).get("cross_section") or {}).get("results") or {}
    thermal = None
    gamma_c = xs_res.get("core_fraction")
    if gamma_c is None:                      # designs made before 15B: from the saved records
        F = pump_fields(cfg)
        for f in sorted(ctx.out.glob("results/finalist_*steps.jsonl")) + \
                sorted(ctx.out.glob("results/map_*steps.jsonl")):
            for r in _read_jsonl(f):
                if (abs(r.get("H", -1) - H) < 1e-6 and abs(r.get("W", -1) - W) < 1e-6
                        and r.get("bend_radius") is None and r.get(F["gamma"]) is not None):
                    gamma_c = r[F["gamma"]]
            if gamma_c is not None:
                break
    from tarang.design.assumptions import material_value
    dndt_core, why_core = material_value(cfg, "dn_dT_core")
    dndt_box, why_box = material_value(cfg, "dn_dT_box")
    if gamma_c is not None and (dndt_core is None or dndt_box is None):
        ui.say("Thermal shift of the resonances not computed: the thermo-optic coefficient "
               f"of the {'core' if dndt_core is None else 'BOX'} is "
               f"{why_core if dndt_core is None else why_box}.")
    elif gamma_c is not None:
        thermal = physics.thermal_shift_pm_per_K(wl, ng, gamma_c, dndt_core, dndt_box)
        ui.say(f"Thermal shift of the resonances: {thermal[0]:.1f} to {thermal[1]:.1f} pm/K "
               f"(core fraction {gamma_c:.2f}; rest in air to rest in the BOX)")
    if prof.get("DW_nm") and prof.get("DW_nm") != "none in band":
        ui.say(f"Dispersive waves (D_int = 0) at {prof['DW_nm']} nm")
    return dict(radius_um=R, fsr_ghz=fsr_r, n_group=ng, loss_db_cm=total, bend_loss_db_cm=bend_loss,
                thermal_shift_pm_K=list(thermal) if thermal else None, dw_nm=prof.get("DW_nm"),
                scattering_loss_db_cm=scat, absorption_loss_db_cm=absl, q_intrinsic=qi,
                measured_loss=measured,
                D2_2pi_MHz=_num(prof.get("D2_2pi_MHz")), D3_2pi_kHz=_num(prof.get("D3_2pi_kHz")),
                zdw_nm=prof.get("ZDWs_nm"), profile_figure=str(fig),
                bent_mode_shift_nm=bent_info.get("shift_nm"),
                recommend=dict(recommended=dict(radius_um=R0),
                               why=f"R = c / (2π n_g FSR) = {physics.radius_for_fsr(fsr, ng):.2f} µm "
                                   f"for {fsr:g} GHz at n_g = {ng:.4f}, rounded to 0.5 µm"))


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _estimate(ctx: Context, sims: dict) -> Optional[float]:
    from tarang.utilities.cloud_run import estimate_batch_cost
    try:
        return float(estimate_batch_cost(sims))
    except Exception as err:                                     # no key, no network, ...
        ctx.ui.say(f"  Could not get a cost estimate from Tidy3D ({type(err).__name__}: {err}).")
        ctx.ui.say("  Check `tidy3d configure` and the network, then rerun; nothing was run.")
        return None


def stage_gap(ctx: Context) -> dict:
    cfg, ui = ctx.cfg, ctx.ui
    xs, ring = ctx.results("cross_section"), ctx.results("ring")
    H, W, R = xs["height_um"], xs["width_um"], ring["radius_um"]
    wl = cfg.run.wavelength_um
    ui.form(cfg, "Ring-bus gap", [
        dict(section="gap", key="gaps_um", default=_gaps_default, cast=parse_list),
        dict(section="gap", key="span_angle_deg"),
        dict(section="gap", key="over_coupling"),
        dict(section="gap", key="reference", check=lambda v: "" if v in
             ("ring_port", "bus_only", "source") else "answer ring_port, bus_only or source"),
        dict(section="gap", key="fine_steps"),
        dict(section="gap", key="coarse_steps"),
        dict(section="gap", key="band_points",
             check=lambda v: "" if int(v) >= 1 and int(v) % 2 == 1 else "an odd number >= 1"),
        dict(section="gap", key="ring_inner_box_recess_um",
             check=lambda v: "" if 0 <= float(v) < 1 else "0 <= recess < 1 um")])
    gaps = ui.value(cfg, "gap", "gaps_um", default=_gaps_default(cfg), cast=parse_list)
    span = ui.value(cfg, "gap", "span_angle_deg")
    K = ui.value(cfg, "gap", "over_coupling")
    reference = ui.value(cfg, "gap", "reference", check=lambda v: "" if v in
                         ("ring_port", "bus_only", "source")
                         else "answer ring_port, bus_only or source")
    fine = ui.value(cfg, "gap", "fine_steps")
    coarse = ui.value(cfg, "gap", "coarse_steps")
    ui.value(cfg, "run", "max_cost_per_run")
    ui.value(cfg, "run", "max_total_cost")

    from tarang.geometries.partial_ring_resonator import get_active_simulation as partial
    from tarang.ring_resonator.ring_gap_sweep import (BUS_ONLY_FOLDER, bus_only_device,
                                                      ring_gap_sweep)
    from tarang.utilities.sweep_helpers import cache_dir as sweep_cache_dir
    from tarang.design import visuals
    clad_is_air = str(cfg.materials.cladding).lower() == "air"
    geo = dict(wavelength_um=wl, span_angle_rad=math.radians(span), wg_width=W, wg_height=H,
               core_medium=ctx.medium(cfg.materials.core), box_medium=ctx.medium(cfg.materials.box),
               box_height=cfg.stack.box_height_um,
               top_cladding_medium=None if clad_is_air else ctx.medium(cfg.materials.cladding),
               top_cladding_height=0.0 if clad_is_air else cfg.stack.cladding_height_um,
               fine_steps_per_wvl=fine, coarse_steps_per_wvl=coarse)
    extra = gap_builder_options(cfg, ctx.medium)
    if extra.get("profile"):
        from tarang.waveguide.dispersion_mapping.profile import Profile
        ui.say(f"  Cross-section profile under the ring and the bus: "
               f"{Profile.from_record(extra['profile']).label()} (the ring-hole BOX pocket "
               "is not used: the profile sets the BOX around the ring).")
    folder = ctx.out / "cloud" / "gap_sweep"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        devices = {g: partial(radius=R, gap=g, **geo, **extra) for g in gaps}
    for msg in sorted({str(w.message) for w in caught}):
        ui.say(f"  Note from the builder: {msg}")
    jobs = {f"gap_{g:g}": (d, sweep_cache_dir(folder, d)) for g, d in devices.items()}
    if reference == "bus_only":
        ref = bus_only_device(devices[max(gaps)])
        jobs["bus_only"] = (ref, folder / BUS_ONLY_FOLDER)
    todo = {k: d.sim for k, (d, cache) in jobs.items() if not d.is_cached(cache)}

    mid = devices[sorted(gaps)[len(gaps) // 2]]
    zc = H / 2
    bus = next((st.geometry.bounds for st in mid.sim.structures if st.name == "Bus_Waveguide"),
               ((0, -W / 2, 0), (0, W / 2, 0)))
    yb = 0.5 * (bus[0][1] + bus[1][1])                 # bus centre line (y)
    visuals.safe(ctx, "gap geometry", visuals.sim_views, mid.sim,
                 ctx.path("figures", "4a_gap_geometry.png"),
                 [dict(z=zc, title=f"top view at z = {zc:.2f} µm (gap {mid.gap} µm)"),
                  dict(z=zc, xlim=(-8, 8), ylim=(yb - 2 * W - 1, yb + 2 * W + mid.gap + 2),
                       title="coupling region"),
                  dict(x=0, ylim=(-2.0, H + 2.0), xlim=(yb - 3 * W, yb + 3 * W + mid.gap),
                       title="cross-section through the coupling point (x = 0)")],
                 f"Partial ring ({span:g}°, R = {R} µm) next to the bus: one of {len(gaps)} gaps",
                 notes=("The ring arcs end inside the simulation box (no absorbers at their ends). "
                        + {"ring_port": "Coupled power: read where light enters the ring arc.",
                           "bus_only": "A bus-only copy (ring removed) is run once as the reference.",
                           "source": "Coupled power: 1 - through power relative to the source."}
                        [reference]))
    ui.say(f"{len(jobs)} simulations ({len(gaps)} gaps" + (" + the bus alone" if reference ==
           "bus_only" else "") + f"), {len(todo)} not computed yet.")
    cost = _estimate(ctx, todo) if todo else 0.0
    if cost is None or (todo and not ctx.account_ok(cost)):
        return dict(skipped=True)
    if not ui.proceed(f"ring-bus gap sweep, {len(todo)} cloud FDTD runs (R = {R} um, "
                      f"{span:g}° partial ring)", cost, ctx.budget_left):
        return dict(skipped=True)

    ctx.sim_pictures({f"gap {g:g} µm": (d.sim, d._readable_name()) for g, d in devices.items()},
                     z=H / 2)
    volume = 2 * math.pi * R * W * H
    with ctx.cloud_limit(), ctx.cloud_progress("gap sweep", len(jobs)), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)        # already shown above
        crit = ring_gap_sweep(gaps, folder, R, ring["q_intrinsic"], volume,
                              n_group=ring["n_group"], reference=reference,
                              **{k: v for k, v in geo.items() if k != "span_angle_rad"},
                              span_angle_rad=math.radians(span), builder_kwargs=extra)
    ctx.add_spent(cost, f"gap sweep, {len(todo)} runs")
    g_crit = crit["critical_gap_um"]
    g_over = physics.gap_for_over_coupling(crit, K) if K and K != 1 else None

    # per-gap table and figure (crit lists follow the order of `gaps`)
    pos = {float(g): i for i, g in enumerate(gaps)}
    g_sorted = np.asarray(crit["sorted_gaps_um"], float)
    idx = [pos[float(g)] for g in g_sorted]
    coupled = 1 - np.asarray(crit["through_power"], float)[idx]
    raw = 1 - np.asarray(crit["through_power_source"], float)[idx]
    ref_power = crit.get("reference_through_power")
    per_gap = [dict(gap_um=float(g), coupled_power=float(c), one_minus_T_source=float(r),
                    theta_rad=float(th), used_in_fit=bool(m))
               for g, c, r, th, m in zip(g_sorted, coupled, raw,
                                         np.asarray(crit["theta_raw_rad"]),
                                         np.asarray(crit["fit_mask"]))]
    ui.table(per_gap, formats={"coupled_power": ".3e", "one_minus_T_source": ".3e",
                               "theta_rad": ".4f"})
    if reference != "source":
        floor = float(np.median(raw[-2:] - coupled[-2:])) if len(raw) >= 2 else 0.0
        ui.say(f"  coupled_power is the light entering the ring ({reference}); 1 - T relative "
               f"to the source carries a gap-independent excess of about {floor:.1e} "
               "(numerical loss on the bus), which is not coupling.")
    target = crit["target_cross_power"]
    targets = {"critical": target}
    if g_over is not None:
        targets[f"over-coupled K = {K:g}"] = min(K * target, 0.999)
    fig = visuals.safe(ctx, "gap coupling", visuals.gap_coupling, g_sorted,
                       raw if reference != "source" else None, coupled, crit.get("fit_params"),
                       targets, ctx.path("figures", "4b_gap_coupling.png"),
                       {"critical": g_crit, f"over-coupled K = {K:g}": g_over},
                       crit.get("fit_r_squared_log_theta"))
    cmt = gap_extras(ctx, dict(critical_gap_um=g_crit, target_cross_power=target, gaps_um=list(gaps),
                               fit=crit.get("fit_params"), folder=str(folder)), devices)
    rows = [dict(regime="critical (K = 1)", gap_um=g_crit, Q_loaded=physics.loaded_q(ring["q_intrinsic"], 1))]
    if g_over is not None:
        rows.append(dict(regime=f"over-coupled (K = {K:g})", gap_um=g_over,
                         Q_loaded=physics.loaded_q(ring["q_intrinsic"], K)))
    ui.table(rows, formats={"gap_um": ".3f", "Q_loaded": ".3g"})
    if crit.get("critical_gap_extrapolated"):
        ui.say("  Note: the critical gap lies outside the fitted gaps (extrapolated); add "
               "gaps around it and rerun this stage.")
    table = ctx.path("tables", "gap_sweep.csv")
    with open(table, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(per_gap[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(per_gap)
    return dict(critical_gap_um=g_crit, over_coupling=K, over_coupled_gap_um=g_over,
                extrapolated=bool(crit.get("critical_gap_extrapolated")),
                q_loaded_critical=physics.loaded_q(ring["q_intrinsic"], 1),
                q_loaded_over=physics.loaded_q(ring["q_intrinsic"], K) if g_over else None,
                fit=crit.get("fit_params"), fit_r2=crit.get("fit_r_squared_log_theta"),
                fit_gap_range_um=crit.get("fit_gap_range_um"), reference=reference,
                reference_through_power=ref_power, target_cross_power=target,
                span_angle_deg=span, gaps_um=list(gaps), per_gap=per_gap, table=str(table),
                figure=str(fig) if fig else None, estimated_cost=cost, folder=str(folder),
                mesh_steps=[fine, coarse], band_points=int(cfg.gap.band_points),
                ring_inner_box_recess_um=float(extra["inner_box_recess_um"]),
                **({"cross_section_profile": extra["profile"]} if extra.get("profile") else {}),
                coupled_mode_check=cmt or None,
                recommend=dict(recommended=dict(critical_gap_um=g_crit, over_coupled_gap_um=g_over,
                                                over_coupling=K),
                               why="over-coupling (K = Q_i/Q_c > 1) sends more of the comb to the "
                                   "bus and keeps the ring over-coupled if the gap comes out "
                                   "slightly wide; the threshold grows as (1 + K)³ / K, so "
                                   "K ≈ 1.5-2 is the usual compromise. Both gaps are drawn."))


def gap_builder_options(cfg, medium=None) -> dict:
    """Partial-ring builder options from the gap settings: the BOX pocket inside the ring
    and the frequencies the ring-port monitors record (odd count, centred exactly on the
    design frequency, +/-8 %). The values of runs made before Phase 12 (0.1 um, one
    frequency) give the builder's original simulation, bit for bit.

    A cross-section profile ([stack] slab / recess / undercut) is built under the ring and
    the bus (v0.2.0); it then sets the BOX around the ring, so the ring-hole pocket is not
    used (0). ``medium``: key -> fitted medium, for a pedestal of another material."""
    from tarang.design.config import profile_of
    g = cfg.gap
    opts = dict(inner_box_recess_um=float(g.ring_inner_box_recess_um))
    prof = profile_of(cfg)
    if not prof.is_default:
        opts["inner_box_recess_um"] = 0.0
        opts["profile"] = prof.record()
        if prof.pedestal:
            if medium is None:
                raise ValueError("a pedestal material needs the design's media (medium=ctx.medium)")
            opts["pedestal_medium"] = medium(prof.pedestal)
    if pump_mode(cfg) == "TM00":
        opts["mode_pol"] = "tm"                  # launch and record TM00 in the bus and ring
    n = int(g.band_points)
    if n > 1:
        f0 = C_UM / cfg.run.wavelength_um
        opts["monitor_freqs"] = [f0 * (1 + 0.08 * x) for x in np.linspace(-1, 1, n)]
    return opts


def stage_grating(ctx: Context) -> dict:
    """Grating coupler in three small steps, all 2D FDTD with a broadband spectrum:

    A. a coarse map: for each fill factor, periods around its phase-matched period;
    B. retune: shift the period so the peak of the best design lands on the design
       wavelength, and vary the fill factor and the period around it;
    C. fibre position along the grating for the best design.
    Every run records the efficiency spectrum (peak, value at the design wavelength,
    1 dB / 3 dB bandwidths), so a design is judged where it will be used.
    """
    cfg, ui = ctx.cfg, ctx.ui
    xs = ctx.results("cross_section")
    H, wl = xs["height_um"], cfg.run.wavelength_um
    g = cfg.grating
    is_partial = lambda c: c.grating.etch == "partial"  # noqa: E731
    ui.form(cfg, "Grating coupler", [
        dict(section="grating", key="etch",
             check=lambda v: "" if v in ("full", "partial") else "answer full or partial"),
        dict(section="grating", key="etch_depth_um", show=is_partial, default=round(H / 2, 3),
             check=lambda v: "" if 0 < v < H else f"0 < depth < {H}"),
        dict(section="grating", key="fiber_angle_deg"),
        dict(section="grating", key="fiber_tilt",
             check=lambda v: "" if v in ("towards", "away") else "answer towards or away"),
        dict(section="grating", key="mfd_um"),
        dict(section="grating", key="n_teeth"),
        dict(section="grating", key="width_um"),
        dict(section="grating", key="min_feature_um"),
        dict(section="grating", key="bandwidth_um"),
        dict(section="grating", key="fill_factors", cast=parse_list,
             default=lambda c: [0.5, 0.6, 0.7, 0.8, 0.9] if c.grating.etch == "full"
             else [0.4, 0.5, 0.6, 0.7, 0.8]),
        dict(section="grating", key="detuning", cast=parse_list),
        dict(section="grating", key="retune"),
        dict(section="grating", key="centre_peak", show=lambda c: bool(c.grating.retune)),
        dict(section="grating", key="source_x_um", cast=parse_list,
             default=lambda c: [round(c.grating.mfd_um * f, 2) for f in (0.25, 0.375, 0.5, 0.75, 1.0)]),
        dict(section="grating", key="check_3d")])
    etch = ui.value(cfg, "grating", "etch", check=lambda v: "" if v in ("full", "partial")
                    else "answer full or partial")
    depth = H if etch == "full" else ui.value(cfg, "grating", "etch_depth_um", default=round(H / 2, 3),
                                              check=lambda v: "" if 0 < v < H else f"0 < depth < {H}")
    angle = ui.value(cfg, "grating", "fiber_angle_deg")
    tilt = ui.value(cfg, "grating", "fiber_tilt", check=lambda v: "" if v in ("towards", "away")
                    else "answer towards or away")
    mfd = ui.value(cfg, "grating", "mfd_um")
    teeth = ui.value(cfg, "grating", "n_teeth")
    width = ui.value(cfg, "grating", "width_um")
    min_feat = ui.value(cfg, "grating", "min_feature_um")
    band = ui.value(cfg, "grating", "bandwidth_um")
    ffdef = [0.5, 0.6, 0.7, 0.8, 0.9] if etch == "full" else [0.4, 0.5, 0.6, 0.7, 0.8]
    ffs = ui.value(cfg, "grating", "fill_factors", default=ffdef, cast=parse_list)
    detune = ui.value(cfg, "grating", "detuning", cast=parse_list)
    fixed_periods = g.periods_um if "grating.periods_um" in cfg.given else []
    retune = ui.value(cfg, "grating", "retune")
    centre = bool(retune and ui.value(cfg, "grating", "centre_peak"))

    from tarang.grating_coupler.grating_coupler import phase_matched_period, spectrum_summary
    from tarang.utilities.cloud_run import run_batch_cached
    from tarang.design import visuals
    m = cfg.materials
    n_core, n_box = ctx.n(m.core), ctx.n(m.box)
    n_top = 1.0 if str(m.cladding).lower() == "air" else ctx.n(m.cladding)
    n_slab = physics.slab_te_index(n_core, n_box, n_top, H, wl)
    n_groove = n_top if etch == "full" else physics.slab_te_index(n_core, n_box, n_top, H - depth, wl)

    def p_match(ff: float) -> float:
        return phase_matched_period(ff * n_slab + (1 - ff) * n_groove, wl, angle, tilt, n_top)
    sign = "-" if tilt == "towards" else "+"
    ui.say(f"Slab TE index {n_slab:.4f}, groove {n_groove:.4f}. Fibre {angle:g}° from vertical, "
           f"beam travelling {tilt} the waveguide: first-order period "
           f"λ / (n_avg {sign} n_top sin θ) = " +
           ", ".join(f"{p_match(f):.3f} µm (FF {f:g})" for f in ffs))
    sx_mid = round(0.5 * mfd, 2)
    sxdef = [round(mfd * f, 2) for f in (0.25, 0.375, 0.5, 0.75, 1.0)]
    sx_list = ui.value(cfg, "grating", "source_x_um", default=sxdef, cast=parse_list)
    ui.value(cfg, "run", "max_cost_per_run")
    ui.value(cfg, "run", "max_total_cost")

    folder = ctx.out / "cloud" / "grating"

    def device(period, ff, sx, is_3d=False):
        return grating_device(ctx, period, ff, sx, H=H, depth=depth, is_3d=is_3d)

    def feasible(period, ff) -> bool:
        return min(ff, 1 - ff) * period >= min_feat - 1e-9

    results: list[dict] = []

    def run_set(points, label, step, is_3d=False) -> Optional[list[dict]]:
        points = [pt for pt in dict.fromkeys(points) if feasible(pt[0], pt[1])]
        if not points:
            return []
        devs = {pt: device(*pt, is_3d=is_3d) for pt in points}
        todo = {f"gc_{i}": d.sim for i, (pt, d) in enumerate(devs.items())
                if not d.is_cached(folder)}
        cost = _estimate(ctx, todo) if todo else 0.0
        if cost is None or (todo and not ctx.account_ok(cost)):
            return None
        if not ui.proceed(f"{label}: {len(points)} {'3D' if is_3d else '2D'} grating "
                          f"simulations ({len(todo)} not computed yet)", cost, ctx.budget_left):
            return None
        ctx.sim_pictures({f"{label}, P {pt[0]:g}, FF {pt[1]:g}, fibre {pt[2]:g} µm":
                          (d.sim, d._readable_name()) for pt, d in devs.items()})
        if todo:
            jobs = {pt: (d.sim, d._readable_name()) for pt, d in devs.items()
                    if not d.is_cached(folder)}
            ui.say(f"  submitting {len(jobs)} runs together (they run in parallel) ...")
            cap = float(cfg.run.max_cost_per_run) * len(jobs)
            with ctx.cloud_progress(label, 1):
                run_batch_cached({name: (sim, name) for sim, name in jobs.values()}, folder,
                                 max_cost=cap)
        out = []
        for pt, d in devs.items():
            wls, eta = d.get_spectrum(folder)
            summ = spectrum_summary(wls, eta, wl)
            out.append(dict(step=step, period_um=pt[0], fill_factor=pt[1], source_x_um=pt[2],
                            dim="3D" if is_3d else "2D", **summ))
        ctx.add_spent(cost, f"{label} ({len(todo)} runs)")
        results.extend(out)
        ui.table(sorted(out, key=lambda r: -r["efficiency_at_target"])[:8],
                 ["period_um", "fill_factor", "source_x_um", "peak_wavelength_um",
                  "peak_efficiency", "efficiency_at_target", "bandwidth_1db_nm"],
                 {"peak_wavelength_um": ".4f", "peak_efficiency": ".3f",
                  "efficiency_at_target": ".3f", "bandwidth_1db_nm": ".0f"})
        return out

    # ---- preview of the middle design, before any cost question
    f_mid = ffs[len(ffs) // 2]
    preview = device(p_match(f_mid), f_mid, sx_mid)
    visuals.safe(ctx, "grating geometry", visuals.grating_geometry, preview,
                 ctx.path("figures", "5a_grating_geometry.png"),
                 "Grating coupler, 2D FDTD (one of the designs in step A)")

    # ---- A: coarse map
    if fixed_periods:
        pts = [(round(p, 4), f, sx_mid) for f in ffs for p in fixed_periods]
    else:
        pts = [(round(p_match(f) * d, 4), f, sx_mid) for f in ffs for d in detune]
    stage_a = run_set(pts, "A. period x fill factor map", "A")
    if stage_a is None:
        return dict(skipped=True)
    best = _best_grating(stage_a)
    visuals.safe(ctx, "grating map", visuals.grating_landscape, stage_a, best,
                 ctx.path("figures", "5b_grating_map.png"), wl)
    edge = _edge_notes(best, ffs, sorted({r["period_um"] for r in stage_a
                                          if r["fill_factor"] == best["fill_factor"]}))
    edge += _band_edge_note(stage_a, wl, band)

    ff_rows, period_rows, align_rows = [], [], []
    final = best
    if retune:
        # ---- B: retune the period onto the design wavelength, vary FF and period
        scale = wl / best["peak_wavelength_um"]
        P_star = best["period_um"] * scale
        if not best["peak_inside"]:
            ui.say(f"  The best design's peak lies outside the simulated band "
                   f"({wl - band:.3f}-{wl + band:.3f} µm); moving the period towards it.")
        f0 = best["fill_factor"]
        ffs_b = [round(f0 + df, 3) for df in (-0.1, -0.05, 0.0, 0.05, 0.1) if 0.05 < f0 + df < 0.95]
        sx0 = best["source_x_um"]
        pts_ff = [(round(P_star * p_match(f) / p_match(f0), 4), f, sx0) for f in ffs_b]
        pts_p = [(round(P_star * k, 4), f0, sx0) for k in (0.98, 0.99, 1.0, 1.01, 1.02)]
        stage_b = run_set(pts_ff + pts_p, "B. period tuned onto the wavelength; fill factor "
                                          "and period around it", "B")
        if stage_b:
            final = max(stage_b, key=lambda r: r["efficiency_at_target"])
            key = lambda r: (round(r["period_um"], 4), r["fill_factor"], r["source_x_um"])  # noqa: E731
            ff_rows = [r for r in stage_b if key(r) in set(pts_ff)]
            period_rows = [r for r in stage_b if key(r) in set(pts_p)]
            periods_tried = [p for p, _, _ in pts_p]
            if abs(final["fill_factor"] - f0) > 1e-9:
                # ---- B2: the best fill factor differs from the centre one; its period was
                # set only by phase matching, so vary the period around it as well
                f1, p1 = final["fill_factor"], final["period_um"]
                pts_p2 = [(round(p1 * k, 4), f1, sx0) for k in (0.98, 0.99, 1.01, 1.02)]
                stage_b2 = run_set(pts_p2, f"B2. period around the best fill factor ({f1:g})",
                                   "B2")
                if stage_b2:
                    period_rows = stage_b2 + [final]
                    periods_tried = [p for p, _, _ in pts_p2] + [p1]
                    final = max(period_rows, key=lambda r: r["efficiency_at_target"])
            if centre:
                # ---- D: period that puts the peak at the design wavelength
                final = _centre_peak(final, results, run_set, wl, ui)
                if {r["fill_factor"] for r in period_rows} == {final["fill_factor"]}:
                    period_rows = [r for r in results if r["dim"] == "2D"
                                   and r["fill_factor"] == final["fill_factor"]
                                   and r["source_x_um"] == final["source_x_um"]]
                    period_rows = list({r["period_um"]: r for r in period_rows}.values())
            # ---- C: fibre position for the best design
            stage_c = run_set([(final["period_um"], final["fill_factor"], x) for x in sx_list],
                              "C. fibre position along the grating", "C")
            if stage_c:
                align_rows = stage_c + ([final] if final["source_x_um"] not in sx_list else [])
                final = max(align_rows, key=lambda r: r["efficiency_at_target"])
            same_ff = {r["fill_factor"] for r in period_rows} == {final["fill_factor"]}
            edge += _edge_notes(final, ffs_b, periods_tried if same_ff else None,
                                sx_list if stage_c else None)
            if not same_ff:
                edge.append(f"the period was varied at fill factor {f0:g} only; the chosen "
                            f"fill factor {final['fill_factor']:g} uses its phase-matched period.")
    best3d = None
    if ui.value(cfg, "grating", "check_3d"):
        r3 = run_set([(final["period_um"], final["fill_factor"], final["source_x_um"])],
                     "3D check of the final design", "3D", is_3d=True)
        if r3:
            best3d = r3[0]

    # ---- figures and table of the final design
    visuals.safe(ctx, "grating map", visuals.grating_landscape, stage_a, best,
                 ctx.path("figures", "5b_grating_map.png"), wl, final)
    from tarang.design import landscapes
    visuals.safe(ctx, "grating landscape", landscapes.draw_uniform,
                 ctx.path("figures", "5g_grating_landscape.png"), results, final, wl)
    fdev = device(final["period_um"], final["fill_factor"], final["source_x_um"])
    wls, eta = fdev.get_spectrum(folder)
    summ = spectrum_summary(wls, eta, wl)
    summ["target_um"] = wl
    visuals.safe(ctx, "grating spectrum", visuals.grating_spectrum, wls, eta, summ,
                 ctx.path("figures", "5d_grating_spectrum.png"),
                 f"Final grating: P = {final['period_um']:.4f} µm, FF = {final['fill_factor']:.2f}, "
                 f"fibre at {final['source_x_um']} µm")
    if ff_rows or period_rows or align_rows:
        visuals.safe(ctx, "grating sensitivity", visuals.grating_sensitivity, ff_rows,
                     period_rows, align_rows, final, ctx.path("figures", "5c_grating_sensitivity.png"),
                     wl)
    sim_data = fdev._run_sim(folder)
    visuals.safe(ctx, "grating field", visuals.grating_field, sim_data,
                 ctx.path("figures", "5e_grating_field.png"), wl,
                 f"|E| of the final grating at {wl} µm (fibre {tilt} the waveguide)")
    visuals.safe(ctx, "final grating geometry", visuals.grating_geometry, fdev,
                 ctx.path("figures", "5f_grating_final_geometry.png"), "Final grating coupler")
    spec = ctx.path("tables", "grating_spectrum_final.csv")
    with open(spec, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["wavelength_um", "efficiency", "efficiency_db"])
        for x, e in zip(wls, eta):
            w.writerow([round(float(x), 6), float(e), round(10 * math.log10(max(float(e), 1e-12)), 4)])
    table = ctx.path("tables", "grating_sweep.csv")
    with open(table, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    ui.say(f"\nFinal grating: period {final['period_um']:.4f} µm, fill factor "
           f"{final['fill_factor']:.2f}, fibre at {final['source_x_um']} µm on the grating: "
           f"{summ['efficiency_at_target'] * 100:.1f} % ({-summ['loss_db_at_target']:.2f} dB) "
           f"at {wl} µm; peak {summ['peak_efficiency'] * 100:.1f} % at "
           f"{summ['peak_wavelength_um'] * 1e3:.1f} nm; 1 dB bandwidth "
           f"{summ['bandwidth_1db_nm']:.0f} nm ({summ['band_1db_lo_um'] * 1e3:.0f}-"
           f"{summ['band_1db_hi_um'] * 1e3:.0f} nm).")
    for note in dict.fromkeys(edge):
        ui.say("  Note: " + note)
    return dict(etch=etch, etch_depth_um=depth, fiber_angle_deg=angle, fiber_tilt=tilt,
                mfd_um=mfd, n_teeth=teeth, width_um=width, period_um=final["period_um"],
                fill_factor=final["fill_factor"], source_x_um=final["source_x_um"],
                efficiency_2d=summ["efficiency_at_target"], loss_db_2d=summ["loss_db_at_target"],
                peak_efficiency_2d=summ["peak_efficiency"],
                peak_wavelength_um=summ["peak_wavelength_um"],
                bandwidth_1db_nm=summ["bandwidth_1db_nm"], bandwidth_3db_nm=summ["bandwidth_3db_nm"],
                band_1db_um=[summ["band_1db_lo_um"], summ["band_1db_hi_um"]],
                centre_peak=centre,
                recommend=dict(recommended=dict(period_um=final["period_um"],
                                                fill_factor=final["fill_factor"],
                                                source_x_um=final["source_x_um"]),
                               why="highest efficiency in the period × fill-factor map, the "
                                   "period then tuned so the peak sits on the design wavelength, "
                                   "and the best fibre position"),
                efficiency_3d=best3d and best3d["efficiency_at_target"],
                period_estimate_um=p_match(final["fill_factor"]), n_slab=n_slab, n_groove=n_groove,
                bandwidth_um=band, min_feature_um=min_feat, runs=len(results), table=str(table),
                spectrum_table=str(spec), notes=list(dict.fromkeys(edge)),
                final_sim=str(folder / fdev.get_dir_name() / "simulation.json"))


def grating_device(ctx: Context, period: float, ff: float, sx: float, *, H: float,
                   depth: float, angle: Optional[float] = None, is_3d: bool = False,
                   mesh: float = 1.0, teeth: Optional[list] = None,
                   sidewall_deg: Optional[float] = None, boundary: Optional[str] = None):
    """The grating-coupler device of this design (2D unless ``is_3d``). ``angle``
    overrides the fibre angle, ``mesh`` scales the mesh steps on top of grating.mesh_scale
    (tolerance and mesh checks) and ``sidewall_deg`` slopes the teeth's walls (sidewall
    check; widths at checks.sidewall_reference); the defaults give exactly the grating
    stage's simulations."""
    from tarang.grating_coupler.grating_coupler import GratingConfig, GratingCoupler
    cfg = ctx.cfg
    m, g = cfg.materials, cfg.grating
    handle = None if str(m.handle).lower() == "none" else ctx.medium(m.handle)
    clad = None if str(m.cladding).lower() == "air" else ctx.medium(m.cladding)
    gcfg = GratingConfig(wavelength_um=cfg.run.wavelength_um,
                         theta_deg=abs(g.fiber_angle_deg if angle is None else angle),
                         mfd=g.mfd_um, source_x=sx, source_gap=2.0, core_height=H,
                         top_cladding_height=cfg.stack.cladding_height_um,
                         box_height=cfg.stack.box_height_um, handle_height=3.0,
                         etch_depth=depth, period=round(period, 4), ff=round(ff, 4),
                         n_teeth=len(teeth) if teeth else g.n_teeth, w_grating=g.width_um,
                         pol_angle=math.pi / 2, buffer=3.0, fiber_tilt=g.fiber_tilt,
                         bandwidth_um=g.bandwidth_um,
                         teeth=tuple((float(a), float(b)) for a, b in teeth) if teeth else None,
                         sidewall_deg=90.0 if sidewall_deg is None else float(sidewall_deg),
                         sidewall_ref=str(getattr(cfg.checks, "sidewall_reference", "top")),
                         boundary=str(boundary or getattr(g, "boundary", "pml") or "pml"))
    m_all = float(mesh) * float(getattr(g, "mesh_scale", 1.0) or 1.0)
    kw = {} if abs(m_all - 1.0) < 1e-12 else dict(fine_steps_per_wvl=int(round(15 * m_all)),
                                                  coarse_steps_per_wvl=int(round(10 * m_all)))
    return GratingCoupler.from_config(gcfg, core_medium=ctx.medium(m.core),
                                      box_medium=ctx.medium(m.box), handle_medium=handle,
                                      top_cladding_medium=clad, is_3d=is_3d, **kw)


# Largest loss at the design wavelength that centring the efficiency peak may cost (v0.1.5).
CENTRE_PEAK_MAX_LOSS_DB = 0.5


def _centre_peak(design: dict, results: list[dict], run_set, wl: float, ui,
                 tol_um: float = 0.001, max_runs: int = 3) -> dict:
    """Step D: move the period, at the design's fill factor and fibre position, until the
    efficiency peak sits within ``tol_um`` of ``wl``.

    The peak wavelength follows the period almost linearly (first-order Bragg condition
    λ_peak ≈ Λ (n_avg − sin θ)), so the next period is interpolated between the two runs
    whose peaks lie closest to ``wl`` on either side (secant step). Returns the run whose
    peak is closest to ``wl``.
    """
    def same(r):                                # peaks at the band edge are not reliable
        return (r["dim"] == "2D" and r.get("peak_inside", True)
                and r["fill_factor"] == design["fill_factor"]
                and r["source_x_um"] == design["source_x_um"])

    def closest():
        return min((r for r in results if same(r)),
                   key=lambda r: abs(r["peak_wavelength_um"] - wl))

    for _ in range(max_runs):
        best = closest()
        if abs(best["peak_wavelength_um"] - wl) <= tol_um:
            break
        rows = sorted({r["period_um"]: r for r in results if same(r)}.values(),
                      key=lambda r: r["period_um"])
        below = [r for r in rows if r["peak_wavelength_um"] < wl]
        above = [r for r in rows if r["peak_wavelength_um"] > wl]
        if below and above:
            a = max(below, key=lambda r: r["peak_wavelength_um"])
            b = min(above, key=lambda r: r["peak_wavelength_um"])
        elif len(rows) >= 2:
            a, b = sorted(rows, key=lambda r: abs(r["peak_wavelength_um"] - wl))[:2]
        else:                                    # one run only: λ_peak proportional to Λ
            a = b = rows[0]
        if a is b or a["peak_wavelength_um"] == b["peak_wavelength_um"]:
            period = a["period_um"] * wl / a["peak_wavelength_um"]
        else:
            slope = (b["period_um"] - a["period_um"]) / (b["peak_wavelength_um"]
                                                         - a["peak_wavelength_um"])
            period = a["period_um"] + slope * (wl - a["peak_wavelength_um"])
        period = round(period, 4)
        if any(abs(r["period_um"] - period) < 5e-5 for r in rows):
            break                                # the 0.1 nm period grid is reached
        got = run_set([(period, design["fill_factor"], design["source_x_um"])],
                      f"D. period {period:.4f} µm to put the peak at {wl * 1e3:.0f} nm", "D")
        if not got:
            break
    best = closest()
    ui.say(f"  Peak at {best['peak_wavelength_um'] * 1e3:.1f} nm with period "
           f"{best['period_um']:.4f} µm (fill factor {best['fill_factor']:g}).")
    lost = 10 * math.log10(max(design["efficiency_at_target"], 1e-9)
                           / max(best["efficiency_at_target"], 1e-9))
    if lost > CENTRE_PEAK_MAX_LOSS_DB:
        # The peak did not follow the period as phase matching says it should (a rippled
        # or strongly reflecting grating): centring it would cost efficiency at the design
        # wavelength, which is what the device needs. Keep the better design.
        ui.say(f"  Centring the peak would cost {lost:.1f} dB at {wl * 1e3:.0f} nm "
               f"({best['efficiency_at_target'] * 100:.1f} % against "
               f"{design['efficiency_at_target'] * 100:.1f} %), more than "
               f"{CENTRE_PEAK_MAX_LOSS_DB:g} dB: the design with the higher efficiency at "
               f"{wl * 1e3:.0f} nm is kept (period {design['period_um']:.4f} µm, peak at "
               f"{design['peak_wavelength_um'] * 1e3:.1f} nm).")
        return design
    return best


def _best_grating(rows: list[dict]) -> dict:
    """Highest peak efficiency, preferring designs whose peak lies inside the band."""
    inside = [r for r in rows if r["peak_inside"]] or rows
    return max(inside, key=lambda r: r["peak_efficiency"])


def _band_edge_note(rows: list[dict], wl: float, band: float) -> list[str]:
    """A note when some designs peak at the end of the simulated band: their peak efficiency
    and peak wavelength are bounds, not values (marked ≥ / ≤ in figures 5b and 5g)."""
    out = [r for r in rows if str(r.get("peak_inside", True)).strip().lower()
           in ("false", "0", "0.0", "no")]
    if not out:
        return []
    return [f"{len(out)} of the {len(rows)} step-A designs peak at the end of the simulated band "
            f"({(wl - band) * 1e3:.0f}-{(wl + band) * 1e3:.0f} nm): their peak efficiency is a "
            "lower bound and their true peak lies outside the band (marked ≥ / ≤ in figures 5b "
            "and 5g). They are not chosen as the best design while a design peaks inside the "
            "band; widen [grating] bandwidth_um to see their true peaks."]


def _edge_notes(best: dict, ffs, periods=None, positions=None) -> list[str]:
    """Warnings when the best design sits at the edge of a swept range."""
    notes = []
    if len(ffs) > 1 and best["fill_factor"] in (min(ffs), max(ffs)):
        notes.append(f"the best fill factor ({best['fill_factor']}) is at the edge of the range "
                     f"tried ({min(ffs)}-{max(ffs)}); the optimum may lie beyond it.")
    if periods and len(periods) > 1 and best["period_um"] in (min(periods), max(periods)):
        notes.append(f"the best period ({best['period_um']} µm) is at the edge of the periods "
                     "tried for its fill factor.")
    if positions and len(positions) > 1 and best["source_x_um"] in (min(positions), max(positions)):
        notes.append(f"the best fibre position ({best['source_x_um']} µm) is at the edge of the "
                     "positions tried.")
    return notes


def stage_layout(ctx: Context) -> dict:
    from tarang.design import layout
    return layout.export(ctx)


def stage_report(ctx: Context) -> dict:
    from tarang.design import report
    return report.write(ctx)


STAGES: list[tuple[str, str, str, Callable[[Context], dict]]] = [
    ("materials", "Materials", "local", stage_materials),
    ("cross_section", "Waveguide cross-section (H x W)", "local", stage_cross_section),
    ("ring", "Ring radius, losses, Q, integrated dispersion", "local", stage_ring),
    ("waveguides", "Test waveguides: bend loss, spiral radius, cutback lengths", "local",
     lambda ctx: __import__("tarang.design.waveguides", fromlist=["stage_waveguides"]).stage_waveguides(ctx)),
    ("gap", "Ring-bus gap (critical and over-coupled)", "cloud", stage_gap),
    ("grating", "Grating coupler", "cloud", stage_grating),
    ("checks", "Checks: tolerances, mode families, losses, band, grating budget", "cloud",
     lambda ctx: __import__("tarang.design.checks", fromlist=["stage_checks"]).stage_checks(ctx)),
    ("taper", "Taper: grating width for the fibre and taper length (EME)", "cloud",
     lambda ctx: __import__("tarang.design.taper", fromlist=["stage_taper"]).stage_taper(ctx)),
    ("apodise", "Apodised grating (scattering shaped like the fibre mode)", "cloud",
     lambda ctx: __import__("tarang.design.apodise", fromlist=["stage_apodise"]).stage_apodise(ctx)),
    ("focus", "Focusing grating (curved teeth, short focusing slab)", "cloud",
     lambda ctx: __import__("tarang.design.focus", fromlist=["stage_focus"]).stage_focus(ctx)),
    ("edge", "Edge coupler: facet width for the lensed fibre, taper shape and length, facet in 3D",
     "cloud", lambda ctx: __import__("tarang.design.edge", fromlist=["stage_edge"]).stage_edge(ctx)),
    ("layout", "Layout (GDS) and parameter export", "local", stage_layout),
    ("device", "Whole device: fibre-to-fibre spectrum, every resonance (circuit model)", "local",
     lambda ctx: __import__("tarang.design.circuit", fromlist=["stage_device"]).stage_device(ctx)),
    ("report", "Report and tables", "local", stage_report),
]
STAGE_NAMES = [s[0] for s in STAGES]

# Settings each stage depends on: a change reruns that stage and the ones after it.
DEPENDS = {
    "materials": ("run.wavelength_um", "run.band_um", "materials", "stack.crystal_cut",
                  "stack.propagation"),
    "cross_section": ("stack", "cross_section"),
    "ring": ("run.goal", "ring", "measured.q_intrinsic", "measured.propagation_loss_db_cm"),
    "waveguides": ("run.goal", "waveguides", "measured.q_intrinsic", "measured.propagation_loss_db_cm"),
    "gap": ("gap",),
    "grating": ("grating",),
    "checks": ("checks",),
    "taper": ("taper",),
    "apodise": ("apodise",),
    "focus": ("focus",),
    "edge": ("run.coupling", "edge"),
    "layout": ("layout", "assumptions.gamma_model", "assumptions.n2_m2_w",
               "assumptions.n2_convention"),
    "device": ("device",),
    "report": (),
}


# Stages that belong to one design goal only (run.goal); the others run for every goal.
STAGE_GOALS = {"ring": ("comb_ring",), "gap": ("comb_ring",), "waveguides": ("loss_test",)}
GOALS = ("comb_ring", "loss_test")
STAGE_COUPLING = {"grating": ("grating",), "taper": ("grating",), "apodise": ("grating",),
                  "focus": ("grating",), "edge": ("edge",)}
COUPLINGS = ("grating", "edge")


def coupling(cfg: DesignConfig) -> str:
    return str(getattr(cfg.run, "coupling", "grating") or "grating").lower()


def applies(stage: str, cfg: DesignConfig) -> bool:
    """Whether a stage is part of this design: its goal (run.goal) and the way light is
    coupled to the chip (run.coupling)."""
    goal = str(getattr(cfg.run, "goal", "comb_ring") or "comb_ring")
    return goal in STAGE_GOALS.get(stage, GOALS) and \
        coupling(cfg) in STAGE_COUPLING.get(stage, COUPLINGS)


# Version of the figures' drawing: a run made with an older version gets its figures redrawn
# from saved results when its report is written (checks.redraw_saved_figures).
FIGURE_VERSION = 4


# Settings that only label where a value came from (the values themselves are hashed):
# changing them must not repeat a stage.
KEY_IGNORE = {"ring": {"loss_preset"},
              "grating": {"fiber"},                  # a label: the MFD itself is in the key
              "edge": {"fiber"},
              "cross_section": {"stop_after_map", "compare", "mesh_ladder"}}


def settings_key(cfg: DesignConfig, stage: str) -> str:
    """Hash of every setting this stage and the stages before it depend on."""
    parts = {}
    for name in STAGE_NAMES[:STAGE_NAMES.index(stage) + 1]:
        if name != stage and not applies(name, cfg):
            continue                                  # settings of another goal's stages
        for dep in DEPENDS[name]:
            sec, _, key = dep.partition(".")
            val = getattr(cfg, sec)
            if (dep == "run.goal" and getattr(val, key) == "comb_ring") or \
                    (dep == "run.coupling" and getattr(val, key) == "grating") or \
                    (sec == "measured" and getattr(val, key) is None) or \
                    (dep == "assumptions.gamma_model" and getattr(val, key) == "core") or \
                    (dep == "assumptions.n2_m2_w" and getattr(val, key) is None) or \
                    (dep == "assumptions.n2_convention" and not getattr(val, key)) or \
                    (dep in ("stack.crystal_cut", "stack.propagation")
                     and not (getattr(val, key) and _crystals_in(cfg))):
                continue                              # the default: keys of older runs unchanged
            parts[dep] = getattr(val, key) if key else {
                k: v for k, v in val.__dict__.items() if k not in KEY_IGNORE.get(sec, ())}
    from tarang.design.config import LEGACY
    for sec, values in LEGACY.items():               # settings added later: a value that
        d = parts.get(sec)                            # reproduces older runs is left out
        if isinstance(d, dict):
            for key, old in values.items():
                if key in d and d[key] == old:
                    d.pop(key)
    if isinstance(parts.get("stack"), dict) and not _crystals_in(cfg):
        for key in ("crystal_cut", "propagation"):    # no crystal: the cut means nothing
            parts["stack"].pop(key, None)
    blob = json.dumps(parts, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:16]
