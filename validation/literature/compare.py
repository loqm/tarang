"""Compare TARANG with published microresonators and waveguides, on any material.

Each row of ``papers.csv`` is one published device and one or more numbers the paper states.
TARANG solves the paper's cross-section (core material, BOX, top cladding and its thickness,
a Damascene trench where the paper's process has one, the mode and the pump wavelength) with
its local mode solver and computes the same quantity. Only numbers a paper states plainly,
and nowhere contradicts, are compared; nothing is fitted.

Quantities (column ``kind``):

* ``d2``: the second-order dispersion of the resonance frequencies,
  omega_mu = omega_0 + D1 mu + D2 mu^2 / 2, from TARANG's beta2 and n_g and the paper's FSR:
  D2 = -(c / n_g) D1^2 beta2, D1 = 2 pi FSR (the bent mode when the paper gives the radius,
  ``bend_radius_um``). With a radius the paper's FSR is a second measured number:
  FSR = c / (2 pi R n_g) must agree too.
* ``window``: the sign of D over a range of widths the paper reports.
* ``sign``: only the sign of D2 (dispersion so close to zero that only the sign is robust).
* ``mode``: n_g, n_eff and A_eff against the paper's (``ng_paper``, ``neff_paper``,
  ``aeff_paper_um2``); A_eff is the transverse-field area (the usual waveguide definition)
  unless the row says otherwise (``aeff_def``: transverse, all_field, poynting; an option
  when the paper does not state its definition).
* ``gamma``: the nonlinear coefficient against the paper's measured gamma: TARANG's gamma in
  the n2's source convention (tarang.design.gamma), with the vectorial value beside it.
  Where the n2 comes from the same measurement, this checks the convention, not n2.
* ``dw``: dispersive-wave frequencies, where the ring's integrated dispersion D_int crosses
  zero away from the pump (``dw_THz``, separated by ';'), from a broadband solve of the bent
  waveguide.

Values a paper does not state (``options``) are each computed and all shown: for example
``mode=TE00|TM00`` or ``cladding=sio2|air`` (several keys separated by ';' give every
combination). A row whose comparison rests on any value the paper does not state
(``not_stated``) can at best be "consistent with the stated values", never "agrees".

Agreement rules, fixed before running (``RULES``): D2 within 20 % with the same sign, or
inside TARANG's band (film +/-10 nm, core index +/-0.01; column ``band``: 'film' or 'none'
for the slow bent-waveguide rows); an FSR within 5 %; n_g, n_eff and A_eff within 10 %;
gamma inside the paper's error bar; dispersive waves within 5 %. Column ``steps``
overrides the mesh of one row.

Run:  python -u validation/literature/compare.py [--steps 70] [--only id1,id2] [--out DIR]
      python validation/literature/compare.py --table      (README table from saved results)

Progress: a time-stamped line as each row, option and solve starts and ends, with the time
taken and a rough estimate of the time left (from the rows done so far), so a long run shows
where it is. Each saved row records what produced it (``run``: TARANG version and commit,
Tidy3D, Python, machine, mesh, wavelengths for dispersive waves, start and end time).
Writes ``literature_comparison.json``, ``.csv``, ``literature_table.md`` and the parity figure
``literature_parity.png`` (default: next to this file, under results/). Free: local mode
solver only.
"""
from __future__ import annotations

import argparse
import csv
from concurrent.futures.process import BrokenProcessPool
import datetime as dt
import itertools
import json
import math
import platform
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
C = 299792458.0
DH = 0.010                                       # film thickness spread for the band (um)
DN = 0.010                                       # core index spread for the band
RULES = dict(d2_rel=0.20, fsr_rel=0.05, mode_rel=0.10, dw_rel=0.05, gvd_rel=0.20)
DW_POINTS = 60                                   # wavelengths for a dispersive-wave row


# ---- progress and provenance ------------------------------------------------------------- #
def log(msg: str) -> None:
    """One time-stamped progress line, shown at once (also when the output goes to a file)."""
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def _minutes(seconds: float) -> str:
    return f"{seconds / 60:.1f} min" if seconds < 5400 else f"{seconds / 3600:.1f} h"


# ---- worker pool -------------------------------------------------------------------------- #
# --workers N: a row's options (or, for a row with one option, its band's solves) run in N
# processes at once. Each solve uses one processor core and, at 70 steps per wavelength,
# 3.5-4 GB of memory, so on a 16 GB laptop 2-3 workers. The numbers are the same as with one.
POOL = None                       # the parent's ProcessPoolExecutor, or None (serial)


def _init_worker(dw_points: int) -> None:
    """In each worker process: the parent's settings (a worker imports this module anew)."""
    global DW_POINTS, POOL
    DW_POINTS = dw_points
    POOL = None                   # no pools inside a worker


def _solve_job(args):
    s, steps, kw = args
    return _solve(s, steps, **kw)


def _solve_many(s: dict, steps: int, kws: list) -> list:
    """The solves of one option (nominal and band), in the pool when there is one."""
    if POOL is None or len(kws) < 2:
        return [_solve(s, steps, **kw) for kw in kws]
    return list(POOL.map(_solve_job, [(s, steps, kw) for kw in kws]))


def _option_job(args):
    kind, row, opt, steps = args
    t0 = time.time()
    name = ", ".join(f"{a} {b}" for a, b in opt.items()) or "as stated"
    log(f"  option ({name}): started in a worker")
    res = KINDS[kind](row, setup(row, opt), steps)
    log(f"  option ({name}): done in {_minutes(time.time() - t0)}")
    return dict(option=opt, **res)


def _variant(H=None, n_shift=0.0, W=None, s=None) -> str:
    """Which solve of a row this is, in words (the band's variants)."""
    if H is not None and s is not None:
        return f"film {1000 * (H - s['H']):+.0f} nm"
    if n_shift:
        return f"core index {n_shift:+.3f}"
    if W is not None:
        return f"width {W:g} um"
    return "nominal"


def provenance(steps, dw_points) -> dict:
    """What produced a result: versions, commit, machine and settings."""
    out = dict(python=platform.python_version(), machine=platform.platform(),
               processor=platform.processor() or platform.machine(), steps=steps,
               dw_points=dw_points)
    try:
        import tarang
        out["tarang"] = tarang.__version__
    except Exception:                                         # noqa: BLE001
        out["tarang"] = "?"
    try:
        import tidy3d
        out["tidy3d"] = tidy3d.__version__
    except Exception:                                         # noqa: BLE001
        out["tidy3d"] = "?"
    try:
        root = HERE.parents[1]
        sha = subprocess.run(["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--",
                                "tarang", "validation"], capture_output=True, text=True,
                               timeout=10).stdout.strip()
        out["commit"] = (sha + (" (with local changes)" if dirty else "")) if sha else "?"
    except Exception:                                         # noqa: BLE001
        out["commit"] = "?"
    return out


def read_papers(path: Path = HERE / "papers.csv") -> list[dict]:
    with open(path, encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r.get("id") and not r["id"].startswith("#")]


def d2_2pi_MHz(beta2_ps2_km: float, ng: float, fsr_GHz: float) -> float:
    """D2/2pi (MHz) from beta2 (ps^2/km), the group index and the FSR (GHz)."""
    beta2 = beta2_ps2_km * 1e-27                 # s^2/m
    d1 = 2 * math.pi * fsr_GHz * 1e9
    return -(C / ng) * d1 ** 2 * beta2 / (2 * math.pi) / 1e6


def fsr_GHz(ng: float, radius_um: float) -> float:
    """FSR = c / (2 pi R n_g)."""
    return C / (2 * math.pi * radius_um * 1e-6 * ng) / 1e9


def _f(row, key, default=None):
    v = (row.get(key) or "").strip()
    return float(v) if v else default


def options_of(row: dict) -> list[dict]:
    """Every combination of the values the paper does not state: [{key: value}, ...]
    ([{}] when the row has none)."""
    spec = (row.get("options") or "").strip()
    if not spec:
        return [{}]
    keys, values = [], []
    for part in spec.split(";"):
        k, _, v = part.partition("=")
        keys.append(k.strip())
        values.append([x.strip() for x in v.split("|") if x.strip()])
    return [dict(zip(keys, combo)) for combo in itertools.product(*values)]


def setup(row: dict, opt: dict) -> dict:
    """The row's cross-section with one option applied."""
    r = dict(row, **opt)
    from tarang.media import crystal
    cut = (r.get("crystal_cut") or "").strip() or None
    prop = (r.get("propagation") or "").strip() or None

    def key(k):                       # a crystal gets the row's orientation ('aln' -> 'aln@z')
        return crystal.oriented(k, cut, prop) if crystal.is_crystal(k) else k
    return dict(core=key(r.get("core") or "si3n4"), box=key(r.get("box") or "sio2"),
                sidewall_deg=_f(r, "sidewall_deg", 90.0),
                box_um=_f(r, "box_um", 4.0), W=_f(r, "width_um"), H=_f(r, "height_um"),
                cladding=key((r.get("cladding") or "air").strip()),
                cladding_um=_f(r, "cladding_um", 2.0),
                damascene=str(r.get("damascene") or "").strip().lower() in {"1", "true", "yes"},
                slab_um=_f(r, "slab_um", 0.0), mode=(r.get("mode") or "TE00").upper(),
                wl=_f(r, "pump_nm") / 1e3, R=_f(r, "bend_radius_um"), fsr=_f(r, "fsr_GHz"),
                aeff_def=(r.get("aeff_def") or "transverse").strip())


def _profile(s: dict):
    from tarang.waveguide.dispersion_mapping.profile import Profile
    return Profile(trench=s["damascene"], slab_um=s["slab_um"])


def _solve(s: dict, steps: int, H=None, n_shift=0.0, W=None) -> dict:
    from tarang.waveguide.dispersion_mapping import core
    air = s["cladding"].lower() in {"air", "none", ""}
    what = _variant(H, n_shift, W, s)
    t0 = time.time()
    log(f"    solve {what}: started")
    r = core.solve_point(H or s["H"], W or s["W"], wl0=s["wl"], span=min(0.2, 0.13 * s["wl"]),
                         steps=steps, core=s["core"], substrate=s["box"], box=s["box_um"],
                         cladding=None if air else s["cladding"],
                         cladding_height=s["cladding_um"], snap=True, n_shift=n_shift,
                         bend_radius=s["R"], profile=_profile(s),
                         sidewall_deg=s["sidewall_deg"], sidewall_ref="top")
    log(f"    solve {what}: done in {_minutes(time.time() - t0)}")
    return r


def _pol(s):
    return "TE0" if s["mode"].startswith("TE") else "TM0"


def _hybrid(mixes) -> dict:
    """The pump mode's largest TE/TM mixture over the nominal solve and the band's solves
    (0 pure, 0.5 even). Above core.HYBRID_MIX the mode is hybrid (e.g. TM00 with TE10 near an
    anticrossing): its dispersion then changes quickly with the geometry, and the comparison
    says so."""
    from tarang.waveguide.dispersion_mapping.core import HYBRID_MIX
    m = [x for x in mixes if x is not None]
    if not m:
        return {}
    return dict(pump_mix=max(m), hybrid=bool(max(m) > HYBRID_MIX))


# ---- one comparison per kind --------------------------------------------------------------- #
def _spreads(row, s) -> tuple:
    """The band's solves besides the nominal one (``band``: full, film or none)."""
    which = (row.get("band") or "full").strip()
    return {"full": (dict(H=s["H"] - DH), dict(H=s["H"] + DH), dict(n_shift=-DN),
                     dict(n_shift=DN)),
            "film": (dict(H=s["H"] - DH), dict(H=s["H"] + DH)), "none": ()}[which]


def cmp_d2(row, s, steps):
    P = _pol(s)
    ref = _f(row, "d2_2pi_MHz")
    nom, *rest = _solve_many(s, steps, [{}] + list(_spreads(row, s)))
    d2 = d2_2pi_MHz(nom[f"beta2_{P}"], nom[f"ng_{P}"], s["fsr"])
    band, mixes = [d2], [nom.get(f"mix_{P}")]
    for r in rest:
        band.append(d2_2pi_MHz(r[f"beta2_{P}"], r[f"ng_{P}"], s["fsr"]))
        mixes.append(r.get(f"mix_{P}"))
    lo, hi = min(band), max(band)
    out = dict(quantity="D2/2pi (MHz)", paper=ref, tarang=round(d2, 4),
               band=[round(lo, 4), round(hi, 4)], ng=round(nom[f"ng_{P}"], 4),
               difference_percent=round(100 * (d2 - ref) / abs(ref), 1), **_hybrid(mixes))
    ok = (d2 > 0) == (ref > 0) and (abs(d2 - ref) <= RULES["d2_rel"] * abs(ref) or lo <= ref <= hi)
    if _f(row, "ng_paper"):                  # the paper's n_g, when it gives one: shown beside
        ngp = _f(row, "ng_paper")
        out.update(ng_paper=ngp, ng_difference_percent=round(100 * (out["ng"] - ngp) / ngp, 1))
    if s["R"] and s["fsr"]:
        f = fsr_GHz(nom[f"ng_{P}"], s["R"])
        out.update(fsr_paper_GHz=s["fsr"], fsr_tarang_GHz=round(f, 2),
                   fsr_difference_percent=round(100 * (f - s["fsr"]) / s["fsr"], 1))
        ok = ok and abs(f - s["fsr"]) <= RULES["fsr_rel"] * s["fsr"]
    out["ok"] = bool(ok)
    return out


def cmp_gvd(row, s, steps):
    """Group-velocity dispersion beta2 (fs²/mm = ps²/km) of a straight waveguide at the pump:
    agrees within 20 % or within the paper's stated scatter (``gvd_err``), whichever is larger."""
    P = _pol(s)
    ref, err = _f(row, "gvd_fs2_mm"), _f(row, "gvd_err", 0.0)
    nom, *rest = _solve_many(s, steps, [{}] + list(_spreads(row, s)))
    g = float(nom[f"beta2_{P}"])
    band, mixes = [g], [nom.get(f"mix_{P}")]
    for r in rest:
        band.append(float(r[f"beta2_{P}"]))
        mixes.append(r.get(f"mix_{P}"))
    lo, hi = min(band), max(band)
    allowed = max(RULES["gvd_rel"] * abs(ref), err)
    ok = abs(g - ref) <= allowed or lo <= ref <= hi
    return dict(quantity="GVD beta2 (fs^2/mm)", paper=ref, paper_error=err, tarang=round(g, 1),
                band=[round(lo, 1), round(hi, 1)], ng=round(nom[f"ng_{P}"], 4),
                difference_percent=round(100 * (g - ref) / abs(ref), 1), **_hybrid(mixes),
                ok=bool(ok))


def cmp_sign(row, s, steps):
    out = cmp_d2(row, s, steps)
    out["ok"] = (out["tarang"] > 0) == (out["paper"] > 0)
    return out


def cmp_window(row, s, steps):
    lo, hi = _f(row, "window_lo_um"), _f(row, "window_hi_um")
    ws = [round(lo + k * (hi - lo) / 4, 4) for k in range(5)]
    P = _pol(s)
    Ds = [r[f"D_{P}"] for r in _solve_many(s, steps, [dict(W=w) for w in ws])]
    return dict(quantity="D (ps/(nm km)) across the widths", paper="anomalous", widths_um=ws,
                tarang=[round(d, 1) for d in Ds], ok=all(d > 0 for d in Ds))


def _overlaps(s, steps):
    from tarang.waveguide.dispersion_mapping import nonlinear as nl
    air = s["cladding"].lower() in {"air", "none", ""}
    log("    overlap solve: started")
    t0 = time.time()
    try:
        return _overlaps_solve(nl, s, steps, air)
    finally:
        log(f"    overlap solve: done in {_minutes(time.time() - t0)}")


def _overlaps_solve(nl, s, steps, air):
    return nl.overlaps(s["H"], s["W"], wl0=s["wl"], steps=steps, box=s["box_um"], core=s["core"],
                       substrate=s["box"], cladding=None if air else s["cladding"],
                       cladding_height=s["cladding_um"], snap=True, snap_sides=2,
                       profile=_profile(s), mode=s["mode"])


def cmp_mode(row, s, steps):
    out, ok = dict(quantity="n_g, n_eff, A_eff (um^2)"), True
    need_ov = _f(row, "neff_paper") or _f(row, "aeff_paper_um2")
    ov = _overlaps(s, steps) if need_ov else None
    P = _pol(s)
    if _f(row, "ng_paper"):
        r = _solve(s, steps)
        ng, ref = r[f"ng_{P}"], _f(row, "ng_paper")
        out.update(ng_paper=ref, ng_tarang=round(ng, 4), ng_difference_percent=round(100 * (ng - ref) / ref, 1),
                   D_tarang=round(r[f"D_{P}"], 1))
        ok &= abs(ng - ref) <= RULES["mode_rel"] * ref
        sign = (row.get("d_sign") or "").strip()
        if sign:
            out["D_sign_paper"] = sign
            ok &= (r[f"D_{P}"] > 0) == (sign == "+")
    if _f(row, "neff_paper"):
        ref = _f(row, "neff_paper")
        out.update(neff_paper=ref, neff_tarang=round(ov["n_eff"], 4),
                   neff_difference_percent=round(100 * (ov["n_eff"] - ref) / ref, 1))
        ok &= abs(ov["n_eff"] - ref) <= RULES["mode_rel"] * ref
    if _f(row, "aeff_paper_um2"):
        ref = _f(row, "aeff_paper_um2")
        a = ov["areas_um2"][s["aeff_def"]]
        out.update(aeff_paper_um2=ref, aeff_tarang_um2=round(a, 4), aeff_definition=s["aeff_def"],
                   aeff_areas_um2={k: round(v, 4) for k, v in ov["areas_um2"].items()},
                   aeff_difference_percent=round(100 * (a - ref) / ref, 1))
        ok &= abs(a - ref) <= RULES["mode_rel"] * ref
    out["ok"] = bool(ok)
    return out


def cmp_gamma(row, s, steps):
    from tarang.design import gamma as gm
    from tarang.media import materials
    ov = _overlaps(s, steps)
    n2 = {}
    for role, key in ov["materials"].items():
        inf = materials.info(key)
        n2[role] = float((inf.n2_m2_w if inf else 0.0) or 0.0)
    inf = materials.info(s["core"])
    conv = (inf.n2_convention if inf and inf.n2_convention else "transverse")
    g = gm.compute(ov, n2, s["wl"], conv)
    ref, err = _f(row, "gamma_paper"), _f(row, "gamma_err", 0.0)
    return dict(quantity="gamma (1/(W m))", paper=ref, paper_error=err,
                tarang=round(g["source"], 1), convention=conv,
                vectorial=round(g["vectorial"], 1), core_only=round(g["core"], 1),
                n2=n2["core"], ok=bool(abs(g["source"] - ref) <= err))


def cmp_dw(row, s, steps):
    from tarang.waveguide.dispersion_mapping import broadband as bb
    want = [float(x) for x in (row.get("dw_THz") or "").split(";") if x.strip()]
    lam = [C / (f * 1e12) * 1e6 for f in want]
    lo, hi = min(lam + [s["wl"]]) * 0.9, max(lam + [s["wl"]]) * 1.1
    air = s["cladding"].lower() in {"air", "none", ""}
    mat = dict(core=s["core"], substrate=s["box"], box=s["box_um"],
               cladding=None if air else s["cladding"], cladding_height=s["cladding_um"],
               snap=True, profile=_profile(s))
    t0 = time.time()
    log(f"    broadband solve, {DW_POINTS} wavelengths {lo:.2f}-{hi:.2f} um: started")

    def progress(done, total):
        el = time.time() - t0
        log(f"    broadband solve: {done}/{total} chunks, {_minutes(el)} so far, "
            f"about {_minutes(el / done * (total - done))} left")
    rec = bb.solve_profile(s["H"], s["W"], lo, hi, DW_POINTS, steps, s["R"], mat=mat,
                           pump=s["wl"], mode=s["mode"], progress=progress)
    log(f"    broadband solve: done in {_minutes(time.time() - t0)}")
    A = bb.analyse(rec, s["R"])
    got = sorted(C / (x * 1e-9) / 1e12 for x in A["dw_nm"])
    pairs = [(w, min(got, key=lambda g: abs(g - w)) if got else None) for w in want]
    ok = bool(got) and all(g is not None and abs(g - w) <= RULES["dw_rel"] * w for w, g in pairs)
    out = dict(quantity="dispersive waves (THz)", paper=want, tarang=[round(g, 1) for g in got],
               matched=[[w, None if g is None else round(g, 1)] for w, g in pairs],
               fsr_tarang_GHz=round(A["FSR_GHz"], 1), D2_2pi_MHz=round(A["D2_2pi_MHz"], 2),
               points=DW_POINTS, wl_um=[round(w, 5) for w in rec["wl"]],
               neff=[None if n is None else round(n, 6) for n in bb._f(rec, "neff")],
               te_frac=bb._f(rec, "te_frac"), core_share=bb._f(rec, "core_share"))
    if s["fsr"]:
        out.update(fsr_paper_GHz=s["fsr"],
                   fsr_difference_percent=round(100 * (A["FSR_GHz"] - s["fsr"]) / s["fsr"], 1))
        ok = ok and abs(A["FSR_GHz"] - s["fsr"]) <= RULES["fsr_rel"] * s["fsr"]
    out["ok"] = ok
    return out


KINDS = {"d2": cmp_d2, "measured": cmp_d2, "simulated": cmp_d2, "sign": cmp_sign,
         "window": cmp_window, "mode": cmp_mode, "gamma": cmp_gamma, "dw": cmp_dw,
         "gvd": cmp_gvd}


def compare_row(row: dict, steps: int | None = None) -> dict:
    """``steps``: the mesh for this row; None uses the row's own ``steps`` (papers.csv), or 70."""
    kind = row["kind"].strip()
    steps = int(steps or _f(row, "steps", 70))
    fn = KINDS[kind]
    results = []
    opts = options_of(row)
    if POOL is not None and len(opts) > 1:       # the options side by side, in the workers
        log(f"  {len(opts)} options in the worker pool")
        results = list(POOL.map(_option_job, [(row["kind"], row, opt, steps) for opt in opts]))
        opts = []
    for k, opt in enumerate(opts, 1):
        name = ", ".join(f"{a} {b}" for a, b in opt.items()) or "as stated"
        log(f"  option {k}/{len(opts)} ({name}): started")
        t0 = time.time()
        s = setup(row, opt)
        res = fn(row, s, steps)
        results.append(dict(option=opt, **res))
        log(f"  option {k}/{len(opts)} ({name}): done in {_minutes(time.time() - t0)}")
    any_ok = any(r["ok"] for r in results)
    unstated = bool((row.get("not_stated") or "").strip()) or len(results) > 1
    if not any_ok:
        outcome = "disagrees"
    elif unstated:
        good = [r["option"] for r in results if r["ok"]]
        outcome = "consistent with the stated values" + (
            " (" + "; ".join(", ".join(f"{k} {v}" for k, v in o.items()) for o in good if o) + ")"
            if any(good) else "")
    else:
        outcome = "agrees"
    return dict(id=row["id"], platform=row.get("platform", ""), reference=row["reference"],
                kind=kind, reference_kind=row.get("reference_kind") or kind,
                stated=row.get("stated", ""), not_stated=row.get("not_stated", ""),
                assumptions=row.get("assumptions", ""), results=results, outcome=outcome,
                ok=any_ok)


# ---- outputs ------------------------------------------------------------------------------ #
def _hybrid_note(r: dict) -> str:
    if not r.get("hybrid"):
        return ""
    return f"; pump mode hybrid (TE/TM mixture up to {r['pump_mix']:.2f})"


def _fmt_result(r: dict) -> str:
    q = r.get("quantity", "")
    if q.startswith("D2"):
        s = f"{r['tarang']:.3g} MHz ({r['difference_percent']:+.0f} %; band {r['band'][0]:.3g}-{r['band'][1]:.3g})"
        if "fsr_tarang_GHz" in r:
            s += f"; FSR {r['fsr_tarang_GHz']:.1f} GHz ({r['fsr_difference_percent']:+.1f} %)"
        if "ng_paper" in r:
            s += f"; n_g {r['ng']:.3f} ({r['ng_difference_percent']:+.1f} %)"
        return s + _hybrid_note(r)
    if q.startswith("n_g"):
        bits = []
        if "ng_tarang" in r:
            bits.append(f"n_g {r['ng_tarang']:.3f} ({r['ng_difference_percent']:+.1f} %)")
        if "neff_tarang" in r:
            bits.append(f"n_eff {r['neff_tarang']:.3f} ({r['neff_difference_percent']:+.1f} %)")
        if "aeff_tarang_um2" in r:
            bits.append(f"A_eff {r['aeff_tarang_um2']:.3f} µm² ({r['aeff_difference_percent']:+.1f} %)")
        if "D_tarang" in r:
            bits.append(f"D {r['D_tarang']:+.0f} ps/(nm·km)")
        return "; ".join(bits)
    if q.startswith("gamma"):
        return (f"{r['tarang']:.0f} /(W·m) ({r['convention']} area); vectorial {r['vectorial']:.0f}")
    if q.startswith("D ("):
        return f"D = {min(r['tarang']):.0f}-{max(r['tarang']):.0f} ps/(nm·km)"
    if q.startswith("dispersive"):
        found = r.get("tarang") or []         # what TARANG found (not the nearest to each)
        waves = ("no dispersive wave in the band" if not found else
                 ", ".join(f"{g:g}" for g in found) + " THz"
                 + (" (one dispersive wave)" if len(found) == 1 else ""))
        return f"{waves}; FSR {r['fsr_tarang_GHz']} GHz"
    if q.startswith("GVD"):
        return (f"{r['tarang']:.0f} fs²/mm ({r['difference_percent']:+.0f} %; band "
                f"{r['band'][0]:.0f}-{r['band'][1]:.0f})" + _hybrid_note(r))
    return str(r.get("tarang"))


def _fmt_paper(row: dict, r: dict) -> str:
    q = r.get("quantity", "")
    if q.startswith("D2"):
        return (f"{r['paper']:g} MHz" + (f"; FSR {r['fsr_paper_GHz']:g} GHz" if "fsr_paper_GHz" in r else "")
                + (f"; n_g {r['ng_paper']:g}" if "ng_paper" in r else ""))
    if q.startswith("n_g"):
        bits = [f"n_g {r['ng_paper']:g}"] if "ng_paper" in r else []
        bits += [f"n_eff {r['neff_paper']:g}"] if "neff_paper" in r else []
        bits += [f"A_eff {r['aeff_paper_um2']:g} µm²"] if "aeff_paper_um2" in r else []
        bits += [f"D {r['D_sign_paper']}"] if "D_sign_paper" in r else []
        return "; ".join(bits)
    if q.startswith("gamma"):
        return f"{r['paper']:g} ± {r['paper_error']:g} /(W·m)"
    if q.startswith("D ("):
        return "anomalous across the widths"
    if q.startswith("dispersive"):
        return ", ".join(f"{w:g}" for w in r["paper"]) + " THz"
    if q.startswith("GVD"):
        return f"{r['paper']:g} ± {r['paper_error']:g} fs²/mm"
    return str(r.get("paper"))


def table_md(res: list[dict]) -> str:
    L = ["| Platform | Paper | Device / quantity | Paper's value | TARANG | Not stated in the paper | Outcome |",
         "| --- | --- | --- | --- | --- | --- | --- |"]
    for x in res:
        for r in x["results"]:
            opt = ", ".join(f"{k} {v}" for k, v in r["option"].items())
            L.append(f"| {x['platform']} | {x['reference']} | {x['stated']}"
                     + (f" — **{opt}**" if opt else "") + f" | {_fmt_paper(x, r)} ({x['reference_kind']})"
                     + f" | {_fmt_result(r)} | {x['not_stated'] or '-'} | "
                     + ("**" + x["outcome"] + "**" if r is x["results"][0] else "") + " |")
    return "\n".join(L) + "\n"


def d2_measured(reference_kind: str) -> bool:
    """Whether a row's D2 reference is a measurement: the part of ``reference_kind`` that
    names D2 when it lists several ("D2 measured; n_g simulated"), else the whole string."""
    parts = [p.strip().lower() for p in reference_kind.split(";")]
    named = [p for p in parts if p.startswith("d2")]
    return "simul" not in (named[0] if named else reference_kind.lower())


def parity_figure(res: list[dict], path: Path) -> None:
    """TARANG against the paper for every D2 row (log axes; open markers: simulated
    references; red edge: a row that disagrees; small grey: an option the paper's stated values
    rule out; whiskers: TARANG's band) and the relative difference of every other number."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.16, 3.2))
    marks = {"Si3N4": "o", "GaP": "s", "AlGaAs": "D", "Ta2O5": "^"}
    rows = []
    for x in res:
        for r in x["results"]:
            opt = ", ".join(f"{v}" for v in r["option"].values())
            other = x["ok"] and not r["ok"]          # an option the paper's values rule out
            if r.get("quantity", "").startswith("D2") and r["paper"] > 0 and r["tarang"] > 0:
                filled = d2_measured(x["reference_kind"])
                m = marks.get(x["platform"], "o")
                if other:
                    a.plot([r["paper"]], [r["tarang"]], m, mfc="none", mec="0.65", ms=4, mew=0.6)
                else:
                    a.errorbar([r["paper"]], [r["tarang"]],
                               yerr=[[r["tarang"] - r["band"][0]], [r["band"][1] - r["tarang"]]],
                               fmt=m, mfc="k" if filled else "white",
                               mec="k" if r["ok"] else "C3", mew=0.8 if r["ok"] else 1.6,
                               ecolor="0.5", ms=5, capsize=2)
            for key in ("ng", "neff", "aeff"):
                if f"{key}_difference_percent" in r:
                    rows.append((f"{x['id']} {key}" + (f" ({opt})" if opt else ""),
                                 r[f"{key}_difference_percent"], other))
    lim = a.get_xlim()
    lo, hi = min(lim[0], a.get_ylim()[0]), max(lim[1], a.get_ylim()[1])
    a.plot([lo, hi], [lo, hi], "k-", lw=0.6)
    a.fill_between([lo, hi], [lo * 0.8, hi * 0.8], [lo * 1.2, hi * 1.2], color="0.9", zorder=0)
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("paper D₂/2π (MHz)"); a.set_ylabel("TARANG D₂/2π (MHz)")
    a.set_title("(a) D₂, ±20 % shaded", fontsize=9)
    if rows:
        b.barh(range(len(rows)), [v for _, v, _ in rows],
               color=["0.8" if o else "0.4" for _, _, o in rows])
        b.set_yticks(range(len(rows)), [k for k, _, _ in rows], fontsize=6.5)
        b.axvspan(-10, 10, color="0.9", zorder=0)
        b.set_xlabel("TARANG - paper (%)")
        b.set_title("(b) n_g, n_eff, A_eff, ±10 % shaded", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def _row(r, steps, workers):
    """One row, in the worker pool when there is one; if a worker is killed (nearly always
    for lack of memory), the row is done again with one process and the pool is not used
    again in this run."""
    global POOL
    try:
        return compare_row(r, steps)
    except BrokenProcessPool:
        POOL.shutdown(wait=False, cancel_futures=True)
        POOL = None
        log(f"  a worker process was killed (usually out of memory: each needs about 4 GB at "
            f"70 steps). {r['id']} is done again with one process, and so are the rows after "
            f"it. Next time use --workers {max(1, workers - 1)}.")
        return compare_row(r, steps)


def main(argv=None) -> int:
    global DW_POINTS, POOL
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--steps", type=int, default=None,
                    help="mesh steps per wavelength for every row (70 for the paper: the "
                         "±10 nm film values are smooth); without it each row uses its own "
                         "`steps` from papers.csv (lower for the slow bent rows), or 70")
    ap.add_argument("--workers", type=int, default=1,
                    help="processes at once: a row's options, or its band's solves, side by "
                         "side (each needs about 4 GB at 70 steps; 2-3 on a 16 GB laptop)")
    ap.add_argument("--dw-points", type=int, default=DW_POINTS,
                    help="wavelengths for the dispersive-wave rows (solved a few at a time, "
                         "so more points cost time, not memory)")
    ap.add_argument("--only", default="", help="comma-separated ids from papers.csv")
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--table", action="store_true",
                    help="only write the table and figure from the saved results")
    a = ap.parse_args(argv)
    DW_POINTS = a.dw_points
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jf = out / "literature_comparison.json"
    saved = {x["id"]: x for x in json.loads(jf.read_text(encoding="utf-8"))} if jf.exists() else {}
    rows = read_papers()
    if a.only:
        keep = set(a.only.split(","))
        unknown = keep - {r["id"] for r in rows}
        if unknown:
            raise SystemExit(f"unknown ids: {', '.join(sorted(unknown))}")
        rows = [r for r in rows if r["id"] in keep]
    if not a.table:
        prov = dict(provenance(a.steps, DW_POINTS), workers=max(1, a.workers))
        log(f"{len(rows)} rows; TARANG {prov['tarang']} ({prov['commit']}), Tidy3D "
            f"{prov['tidy3d']}, Python {prov['python']}; "
            f"steps {a.steps or 'per row'}, dispersive-wave wavelengths {DW_POINTS}, "
            f"{prov['workers']} worker process{'es' if prov['workers'] > 1 else ''}")
        if a.workers > 1:
            from concurrent.futures import ProcessPoolExecutor
            POOL = ProcessPoolExecutor(max_workers=a.workers, initializer=_init_worker,
                                       initargs=(DW_POINTS,))
        t_all, took = time.time(), []
        for i, r in enumerate(rows, 1):
            log(f"row {i}/{len(rows)} {r['id']}: {r['reference']}: started")
            t0 = time.time()
            started = dt.datetime.now().isoformat(timespec="seconds")
            x = _row(r, a.steps, a.workers)
            took.append(time.time() - t0)
            x["run"] = dict(prov, steps=int(a.steps or _f(r, "steps", 70)), started=started,
                            finished=dt.datetime.now().isoformat(timespec="seconds"),
                            seconds=round(took[-1]))
            saved[x["id"]] = x
            left = len(rows) - i
            log(f"row {i}/{len(rows)} {r['id']}: done in {_minutes(took[-1])} -> {x['outcome']}"
                + (f"; {left} row{'s' if left > 1 else ''} left, roughly "
                   f"{_minutes(sum(took) / i * left)} more "
                   f"(from the rows so far)" if left else
                   f"; all {len(rows)} rows done in {_minutes(time.time() - t_all)}"))
            for res in x["results"]:
                opt = ", ".join(f"{k} {v}" for k, v in res["option"].items())
                print(f"  {opt + ': ' if opt else ''}paper {_fmt_paper(x, res)}; TARANG "
                      f"{_fmt_result(res)}")
            print(f"  -> {x['outcome']}")
            jf.write_text(json.dumps(list(saved.values()), indent=1), encoding="utf-8")
        if POOL is not None:
            POOL.shutdown()
            POOL = None
    order = [r["id"] for r in read_papers()]
    res = sorted(saved.values(), key=lambda x: order.index(x["id"]) if x["id"] in order else 1e9)
    flat = [dict(id=x["id"], platform=x["platform"], reference=x["reference"], kind=x["kind"],
                 option=json.dumps(r["option"]), result=json.dumps(r), outcome=x["outcome"])
            for x in res for r in x["results"]]
    with open(out / "literature_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(flat[0]) if flat else ["id"], lineterminator="\n")
        w.writeheader()
        w.writerows(flat)
    (out / "literature_table.md").write_text(table_md(res), encoding="utf-8")
    parity_figure(res, out / "literature_parity.png")
    n_ok = sum(x["ok"] for x in res)
    print(f"{n_ok} of {len(res)} agree or are consistent with the stated values -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
