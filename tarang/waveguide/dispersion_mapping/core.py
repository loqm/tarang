"""
tarang.waveguide.dispersion_mapping.core
=================================
One ridge-waveguide cross-section: polarization-resolved modes and robust dispersion.

All materials come from TARANG's media system (``media.json`` keys), so any core,
substrate or top cladding defined there can be used.  Geometry is built with
``tarang.geometries.ridge_waveguide.get_passive_simulation``; modes are solved with Tidy3D's
LOCAL mode solver (no FlexCredits).

Physics
-------
    D     = -(lambda / c) d2 n_eff / d lambda2          [ps / (nm km)]
    beta2 = -D lambda^2 / (2 pi c)                       [ps^2 / km]
    n_g   = n_eff - lambda d n_eff / d lambda
    D > 0  <=>  anomalous (bright solitons possible)

Improvements over ``RidgeWaveguide.get_dispersion()``
------------------------------------------------------
1. The TE00 (and TM00) mode is identified at the pump and followed across the band by
   the solver's field-overlap tracking, so neither a TE/TM order swap nor a TM00-TE10
   hybridisation whose TE fraction crosses 0.5 can corrupt the second derivative. The
   record keeps how hybrid each pump mode is (``mix_TE0``, ``mix_TM0``).
2. n_eff(lambda) is fitted with a 4th-order polynomial before differentiating.
3. Guided modes are counted per polarization against the highest surrounding index.
4. Mesh is user-set (>= 50 steps/lambda recommended; TARANG's default 20 is ~25 % off in D).
5. Optional Si handle, absorbing boundaries, bent waveguides, and a core-index shift
   (for uncertainty budgets).
6. Two-sided grid snapping (``snap=True``, ``snap_sides=2``, see ``snap_offsets``): every
   result is the mean of two solves whose grid lines sit just inside and just outside the
   core's faces, so it does not depend on how a computer rounds a coordinate.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import tidy3d as td
from tidy3d.plugins.mode import ModeSolver

from tarang import configure_logging, set_tidy3d_log_level
from tarang.media.medium_helper import get_medium
from tarang.geometries import ridge_waveguide as rw

configure_logging(level="WARNING")
set_tidy3d_log_level("ERROR")

C_UM_PS = td.C_0 / 1e12                # speed of light in um/ps
SI_HANDLE = td.Medium(permittivity=3.4757 ** 2)
AIR_KEYS = (None, "", "air", "none")

# Defaults (any key of media.json or a CSV path can replace them): stoichiometric LPCVD
# Si3N4 (Luke et al.) on Malitson fused silica, air top
DEFAULT_CORE = "si3n4"
DEFAULT_SUBSTRATE = "sio2"

from tarang.waveguide.dispersion_mapping.snapping import (  # noqa: E402,F401
    SNAP_OFFSET_UM, SNAP_SIDES, same_snap, snap_offsets, snap_sides_of)


@lru_cache(maxsize=None)
def medium(key: str, wl_min: float = 1.1, wl_max: float = 2.4):
    """TARANG medium (media.json key or CSV path) fitted over [wl_min, wl_max], cached per
    process."""
    return get_medium(key, wl_range=(wl_min, wl_max))


def fit_band(wl_lo: float, wl_hi: float) -> tuple[float, float]:
    """Wavelength range to fit the materials over so that [wl_lo, wl_hi] is covered.

    Telecom work keeps the long-standing 1.1-2.4 um fit (so earlier results are
    reproduced exactly); any band outside it, e.g. around 780 nm, gets a fit over the
    band plus 5 % on each side instead of an extrapolated one."""
    if 1.1 <= wl_lo and wl_hi <= 2.4:
        return 1.1, 2.4
    return round(wl_lo * 0.95, 4), round(wl_hi * 1.05, 4)


def medium_for(key: str, wl_lo: float, wl_hi: float):
    """Medium fitted over a band that covers [wl_lo, wl_hi] (see fit_band)."""
    return medium(key, *fit_band(wl_lo, wl_hi))


def shifted(med, n_shift: float, wl_ref: float = 1.55):
    """Scale a pole-residue medium so its index at wl_ref shifts by n_shift.
    eps(w) is scaled uniformly, which preserves the dispersion shape."""
    if not n_shift:
        return med
    if isinstance(med, td.AnisotropicMedium):         # a crystal: shift every axis alike
        return med.updated_copy(xx=shifted(med.xx, n_shift, wl_ref),
                                yy=shifted(med.yy, n_shift, wl_ref),
                                zz=shifted(med.zz, n_shift, wl_ref))
    n0 = n_of(med, wl_ref)
    k = ((n0 + n_shift) / n0) ** 2
    return med.updated_copy(eps_inf=med.eps_inf * k, poles=[(a, c * k) for (a, c) in med.poles])


def n_of(med, wl_um: float) -> float:
    """Real index at wl_um; for a crystal (anisotropic medium) the largest of its axes, the
    one that bounds every mode's n_eff (search target, guided-mode cutoffs)."""
    f = td.C_0 / wl_um
    if isinstance(med, td.AnisotropicMedium):
        return float(max(np.real(np.sqrt(e)) for e in med.eps_diagonal(f)))
    return float(np.real(np.sqrt(med.eps_model(f))))


def require_straight_if_crystal(*keys, bent: bool) -> None:
    """Refuse a bend or ring in an x- or y-cut crystal (see tarang.media.crystal)."""
    from tarang.media import crystal
    for k in keys:
        if k is not None and not is_air(k):
            level, msg = crystal.check(k, bent)
            if level == "error":
                raise ValueError(msg)


def is_air(key) -> bool:
    return (key if key is None else str(key).lower()) in AIR_KEYS


def stack_label(core=DEFAULT_CORE, substrate=DEFAULT_SUBSTRATE, cladding=None, box=4.0) -> str:
    top = "air" if is_air(cladding) else str(cladding)
    return f"{core} core / {top} top / {box:g} µm {substrate}"


def build_sim(height, width, *, wl0=1.55, steps=50, box=4.0, core=DEFAULT_CORE,
              substrate=DEFAULT_SUBSTRATE, cladding=None, cladding_height=2.0,
              n_shift=0.0, si_handle=False, si_thick=2.0, margin_y=2.0, band=None,
              snap=False, sidewall_deg=90.0, sidewall_ref="top", snap_offset=0.0,
              profile=None):
    """Tidy3D simulation of the cross-section (lengths in um). Materials are fitted over
    a range covering ``band`` (default wl0 +/- 0.1 um). ``snap``: grid lines through the
    four core edges, so the edges sit on cell faces at every mesh (without it, where an
    edge falls inside a cell changes from mesh to mesh). ``sidewall_deg``: angle of the
    etched walls (90 = vertical, the default and the only case before v0.1.3; < 90 the
    core widens downwards), ``width`` being the width at the ``sidewall_ref`` plane
    ('top', 'bottom' or 'middle'; see tarang.geometries.sidewall). ``snap_offset``: move
    the snapped lines this far outside the core (negative: inside; see snap_offsets).
    ``profile``: what the etch leaves around the core (a ``profile.Profile``: partial-etch
    slab, BOX recess with undercut); None or the default profile is a plain strip and leaves
    the simulation exactly as before v0.2.0."""
    lo, hi = band or (wl0 - 0.1, wl0 + 0.1)
    core_m = shifted(medium_for(core, lo, hi), n_shift, wl0)
    sub_m = medium_for(substrate, lo, hi)
    top_m = None if is_air(cladding) else medium_for(cladding, lo, hi)
    wg = rw.get_passive_simulation(
        width=width, height=height, length=2.0, core_medium=core_m, box_medium=sub_m,
        wavelength_um=wl0, box_height=box, top_cladding_medium=top_m,
        top_cladding_height=(cladding_height if top_m is not None else 0.0),
        fine_steps_per_wvl=steps, margin_y=margin_y)
    sim = wg.sim
    from tarang.geometries import sidewall as sw
    vertical = sw.is_vertical(sidewall_deg)
    if not vertical:
        sim = sloped_core(sim, height, width, core_m, sidewall_deg, sidewall_ref)
    if snap:
        pts = sloped_snap_points(width, height, sidewall_deg, sidewall_ref, offset=snap_offset)
        sim = sim.updated_copy(grid_spec=sim.grid_spec.updated_copy(snapping_points=pts))
    if si_handle:
        (x0, y0, z0), (x1, y1, z1) = sim.bounds
        z0_new = z0 - si_thick
        si = td.Structure(geometry=td.Box(center=(0, 0, -box - si_thick),
                                          size=(td.inf, td.inf, 2 * si_thick)), medium=SI_HANDLE)
        sim = sim.updated_copy(center=(sim.center[0], sim.center[1], (z0_new + z1) / 2),
                               size=(sim.size[0], sim.size[1], z1 - z0_new),
                               structures=list(sim.structures) + [si])
    if profile is not None and not profile.is_default:
        from tarang.geometries import sidewall as sw
        from tarang.waveguide.dispersion_mapping.profile import apply
        wb, _ = sw.core_widths(width, height, sidewall_deg, sidewall_ref)
        sim = apply(sim, profile, width_bottom=wb, height=height, box=box,
                    core_medium=core_m, box_medium=sub_m, fill_medium=top_m,
                    pedestal_medium=(medium_for(profile.pedestal, lo, hi)
                                     if profile.pedestal else None),
                    snap=snap, snap_offset=snap_offset)
    return sim


from tarang.geometries.sidewall import SNAP_WALLS  # noqa: E402  (recorded with sloped-wall results)


def sloped_snap_points(width, height, sidewall_deg, sidewall_ref="top", y0=0.0, offset=0.0):
    """Grid lines for a core centred on ``y0``: one per wall, where the wall crosses
    mid-height (the wall itself for vertical walls), plus the core's bottom and top faces
    (z = 0, ``height``). ``offset`` moves every line that far outside the core (negative:
    inside), for two-sided snapping (see snap_offsets).

    Before v0.1.4 both corners of each wall were snapped. Near 90° the two lines of a wall
    are only nanometres apart (12 nm at 89° on a 700 nm film), which leaves a sliver cell
    that a vertical core never has, so 90° was solved on a different mesh from its
    neighbours and jumped off the sweep's trend (1550 nm design: coupling decay 6.17 /µm
    at 90° against 5.57 and 5.52 at 89° and 91°). The mid-height lines move continuously
    into the vertical walls' lines as the angle goes to 90°; the wall itself crosses the
    cells in between (each cell gets the material at its sample points: the local solver
    does no sub-pixel averaging)."""
    from tarang.geometries import sidewall as sw
    wb, wt = sw.core_widths(width, height, sidewall_deg, sidewall_ref)
    half = (wb + wt) / 4 + offset
    return ((None, y0 - half, -offset), (None, y0 + half, height + offset))


def find_core(sim, height, width) -> int:
    """Index of the (vertical-walled) core Box in a cross-section simulation."""
    for i, st in enumerate(sim.structures):
        g = st.geometry
        if (isinstance(g, td.Box) and abs(g.size[1] - width) < 1e-9
                and abs(g.center[2] - height / 2) < 1e-9 and abs(g.size[2] - height) < 1e-9):
            return i
    raise RuntimeError("core structure not found in the cross-section simulation")


def sloped_core(sim, height, width, core_medium, sidewall_deg, sidewall_ref="top"):
    """The cross-section with its core replaced by a trapezoid (sloped walls), the fine
    mesh region widened to cover the wider of its two faces."""
    from tarang.geometries import sidewall as sw
    i = find_core(sim, height, width)
    wb, wt = sw.core_widths(width, height, sidewall_deg, sidewall_ref)
    core = td.Structure(geometry=sw.core_geometry(width, height, sidewall_deg, sidewall_ref),
                        medium=core_medium, name="core_sloped")
    structs = list(sim.structures)
    structs[i] = core
    gs = sim.grid_spec
    extra = max(wb, wt) - width
    overrides = []
    for o in gs.override_structures or []:
        c, sz = o.geometry.center, o.geometry.size
        overrides.append(o.updated_copy(geometry=td.Box(center=c, size=(sz[0], sz[1] + extra, sz[2]))))
    return sim.updated_copy(structures=structs,
                            grid_spec=gs.updated_copy(override_structures=overrides))


def _te_frac(data, m: int, f: int) -> float:
    ey = np.abs(data.Ey.isel(mode_index=m, f=f).values) ** 2
    ez = np.abs(data.Ez.isel(mode_index=m, f=f).values) ** 2
    return float(ey.sum() / (ey.sum() + ez.sum() + 1e-30))


def _nodes(line: np.ndarray, floor: float = 0.1) -> int:
    """Sign changes of a real field line, counting only samples above ``floor`` of its peak
    (so the evanescent tails' noise is not counted as nodes)."""
    peak = float(np.max(np.abs(line))) if line.size else 0.0
    if peak == 0.0:
        return 0
    signs = np.sign(line[np.abs(line) > floor * peak])
    return int(np.sum(signs[1:] != signs[:-1]))


def _family(data, m: int, f: int) -> str:
    """Mode family from the field itself: the dominant transverse component (Ey: TE, Ez: TM)
    and its nodes across the width (y) and the height (z) through its peak, e.g. 'TE10'.
    Unlike the TE/TM fraction alone this keeps a mode's identity where strong hybridisation
    makes the fraction cross 0.5."""
    tf = _te_frac(data, m, f)
    comp = np.squeeze((data.Ey if tf > 0.5 else data.Ez).isel(mode_index=m, f=f).values)
    if comp.ndim != 2:
        return ("TE" if tf > 0.5 else "TM") + "??"
    i, j = np.unravel_index(int(np.argmax(np.abs(comp))), comp.shape)
    a = np.real(comp * np.exp(-1j * np.angle(comp[i, j])))
    return f"{'TE' if tf > 0.5 else 'TM'}{_nodes(a[:, j])}{_nodes(a[i, :])}"


#: largest |n_eff| difference of one mode between the two snapping sides (the sides move
#: the core faces by about one cell: 0.01-0.02 at 50 steps per wavelength)
PAIR_DN = 0.03


def _pair_modes(side_modes: list) -> list:
    """One list of (n_eff, te_frac, family, on_both_sides) from each snapping side's modes
    [(n_eff, te_frac, family)], pairing the same mode on the two sides by its family and the
    nearest n_eff (within PAIR_DN) before averaging. Pairing by rank, as before v0.2.0,
    averaged two different modes where one side has a mode just above cutoff that the other
    does not (e.g. TM10 of a 400 x 500 nm Si3N4 core at 780 nm: 1.4682 on one side, absent on
    the other, so a TE01 substrate-like mode at 1.4513 was averaged with it into a 'guided TE'
    mode at 1.4598). A mode found on one side only keeps that side's values."""
    if len(side_modes) == 1:
        return [(n, tf, fam, True) for n, tf, fam in side_modes[0]]
    a, b = side_modes
    # tolerance: at least PAIR_DN, and three times the sides' difference of the fundamental
    # (a coarse mesh moves every mode more)
    tol = PAIR_DN
    if a and b:
        tol = max(PAIR_DN, 3 * abs(max(t[0] for t in a) - max(t[0] for t in b)))
    free = list(range(len(b)))
    out = []
    for n, tf, fam in a:
        cand = [j for j in free if b[j][2] == fam and abs(b[j][0] - n) <= tol]
        if cand:
            j = min(cand, key=lambda k: abs(b[k][0] - n))
            free.remove(j)
            out.append(((n + b[j][0]) / 2, (tf + b[j][1]) / 2, fam, True))
        else:
            out.append((n, tf, fam, False))
    out += [(b[j][0], b[j][1], b[j][2], False) for j in free]
    return sorted(out, key=lambda t: -t[0])


def pump_curves(neff: np.ndarray, te_frac: np.ndarray, fc: int) -> dict:
    """n_eff(lambda) of TE00 and TM00 from one solve's table ``neff[f, m]`` and TE fractions
    ``te_frac[f, m]``, with mode m the same mode at every frequency (the solver's field-overlap
    tracking from the central frequency, ModeSortSpec track_freq="central").

    TE00 is the highest-index mode with a TE fraction above 0.5 at the pump (frequency index
    ``fc``); TM00 the highest of the others with a TE fraction below 1 - HYBRID_MIX (0.6), so
    where TM00 and TE10 hybridise into two near-even mixtures it is the upper branch on both
    snapping sides, not whichever falls just below 0.5 (for pure modes, TM below 0.4 and TE
    above 0.6, this is the old pick). Each is then FOLLOWED by its index across the band. Picking the highest TE- or TM-like mode at every wavelength instead jumps
    branches where TM00 hybridises with TE10 and the TE fraction crosses 0.5 inside the band:
    x-cut LiNbO3 along z, 1.85 x 0.6 um, core index +0.01, gave a 0.008 step in n_eff and
    beta2 = 1.3e5 fs^2/mm.

    Also returns each pump mode's largest TE/TM mixture across the band, min(t, 1 - t): 0 for
    a pure mode, 0.5 for an even mixture (see HYBRID_MIX)."""
    nf, nm = neff.shape
    te = [m for m in range(nm) if te_frac[fc, m] > 0.5]
    m_te0 = max(te, key=lambda m: neff[fc, m]) if te else None
    tm = [m for m in range(nm) if m != m_te0 and te_frac[fc, m] < 1.0 - HYBRID_MIX]
    m_tm0 = max(tm, key=lambda m: neff[fc, m]) if tm else None

    def curve(m):
        return np.full(nf, np.nan) if m is None else np.asarray(neff[:, m], dtype=float)

    def mix(m):
        if m is None:
            return None
        return round(float(np.max(np.minimum(te_frac[:, m], 1.0 - te_frac[:, m]))), 3)
    return dict(te0=curve(m_te0), tm0=curve(m_tm0), m_te0=m_te0, m_tm0=m_tm0,
                mix_te0=mix(m_te0), mix_tm0=mix(m_tm0))


#: a pump mode whose TE fraction comes within this of 0.5 somewhere in the band is hybrid
#: (the same 0.4-0.6 window as ``_pol``)
HYBRID_MIX = 0.4


def _pol(tf: float) -> str:
    return "TE" if tf > 0.6 else ("TM" if tf < 0.4 else "hybrid")


# ---- the pump mode: TE00 or TM00 -------------------------------------------------------- #
#: record fields of each pump polarisation (the record holds both)
PUMP_FIELDS = {
    "TE": dict(D="D_TE0", beta2="beta2_TE0", ng="ng_TE0", neff="neff_TE", guided="guided_TE",
               guided_margin="guided_TE_margin", aeff="Aeff_TE0_um2", gamma="Gamma_TE0",
               loss="loss_TE0_dB_cm", gap="te0_gap_to_next", hybrid="hybrid_TE",
               other_neff="neff_TM", other_guided="guided_TM", other_D="D_TM0"),
    "TM": dict(D="D_TM0", beta2="beta2_TM0", ng="ng_TM0", neff="neff_TM", guided="guided_TM",
               guided_margin="guided_TM_margin", aeff="Aeff_TM0_um2", gamma="Gamma_TM0",
               loss="loss_TM0_dB_cm", gap="tm0_gap_to_next", hybrid="hybrid_TM",
               other_neff="neff_TE", other_guided="guided_TE", other_D="D_TE0"),
}


def pol_of(mode) -> str:
    """'TE' or 'TM' from 'TE00', 'te', 'TM00', ..."""
    p = str(mode or "TE").strip().upper()
    if p not in ("TE", "TM", "TE0", "TM0", "TE00", "TM00"):
        raise ValueError(f"pump mode {mode!r}: use TE00 or TM00")
    return p[:2]


def pump(r: dict, mode="TE00") -> dict:
    """The pump mode's numbers of a solver record, under neutral names (D, ng, neff[0] = the
    pump's n_eff, guided = how many modes of the pump's polarisation are guided, ...)."""
    return {k: r.get(v) for k, v in PUMP_FIELDS[pol_of(mode)].items()}


def dispersion_from_neff(wls, neff, wl0):
    """D, beta2, n_g at wl0 from a 4th-order fit of n_eff(lambda)."""
    p = np.polyfit(wls - wl0, neff, 4)
    d1, d2 = p[-2], 2.0 * p[-3]
    D = -(wl0 / C_UM_PS) * d2 * 1e6
    beta2 = -D * (wl0 * 1e3) ** 2 / (2 * np.pi * C_UM_PS * 1e3)
    ng = float(np.polyval(p, 0.0)) - wl0 * d1
    resid = float(np.max(np.abs(np.polyval(p, wls - wl0) - neff)))
    return float(D), float(beta2), float(ng), resid


def solve_point(height: float, width: float, *, wl0: float = 1.55, span: float = 0.2,
                npts: int = 9, num_modes: int = 10, steps: int = 50, box: float = 4.0,
                margin: float = 0.005, core: str = DEFAULT_CORE,
                substrate: str = DEFAULT_SUBSTRATE, cladding=None,
                cladding_height: float = 2.0, n_shift: float = 0.0,
                si_handle: bool = False, pml: int = 0,
                bend_radius: float | None = None, snap: bool = False,
                sidewall_deg: float = 90.0, sidewall_ref: str = "top",
                snap_sides: int = SNAP_SIDES, profile=None) -> dict:
    """Analyse one cross-section.

    core / substrate / cladding : media.json keys (cladding None or "air" = air top)
    n_shift     : shift of the core index at 1550 nm (uncertainty studies)
    si_handle   : add a Si handle below the BOX
    pml         : absorbing layers at the mode-plane edges (forced >= 12 for bends/Si)
    bend_radius : bend radius in um to the waveguide centre (None = straight).  Guided
                  counts are NOT meaningful in bends (cladding modes appear); use D,
                  n_g, loss and TE/TM splitting only.
    sidewall_deg, sidewall_ref : etched-wall angle (90 = vertical) and the plane where
                  ``width`` holds (see build_sim)
    snap, snap_sides : grid lines through the core's faces; with ``snap_sides`` 2 (the
                  default) the cross-section is solved twice, the lines just inside and
                  just outside the faces, and every number is the mean of the two
                  (see snap_offsets). The record keeps both values of D and n_g
                  (``snap_split``).
    profile     : partial-etch slab or BOX recess with undercut (see profile.Profile); the
                  record keeps it under ``profile`` (absent for a plain strip)
    """
    bent = bend_radius is not None
    require_straight_if_crystal(core, substrate, cladding, bent=bent)
    if bent or si_handle:
        pml = max(pml, 12)
    lo, hi = wl0 - span / 2, wl0 + span / 2
    wls = np.linspace(lo, hi, npts)
    core_m = shifted(medium_for(core, lo, hi), n_shift, wl0)
    spec_kw = dict(num_modes=num_modes, target_neff=n_of(core_m, wl0))
    # each mode index follows one mode across the band (Tidy3D's default, stated here because
    # the pump-mode curves below rely on it)
    spec_kw["sort_spec"] = td.ModeSortSpec(track_freq="central")
    if pml:
        spec_kw["num_pml"] = (pml, pml)
    if bent:
        spec_kw.update(bend_radius=float(bend_radius), bend_axis=1)
    fc = npts // 2

    def once(offset: float) -> dict:
        sim = build_sim(height, width, wl0=wl0, steps=steps, box=box, core=core,
                        substrate=substrate, cladding=cladding, cladding_height=cladding_height,
                        n_shift=n_shift, si_handle=si_handle, margin_y=(3.0 if bent else 2.0),
                        band=(lo, hi), snap=snap, sidewall_deg=sidewall_deg,
                        sidewall_ref=sidewall_ref, snap_offset=offset, profile=profile)
        plane = td.Box(center=(0, 0, sim.center[2]), size=(0, sim.size[1], sim.size[2]))
        data = ModeSolver(simulation=sim, plane=plane, freqs=td.C_0 / wls,
                          mode_spec=td.ModeSpec(**spec_kw)).solve()
        N = np.array([[float(np.real(data.n_eff.isel(f=fi, mode_index=m))) for m in range(num_modes)]
                      for fi in range(npts)])
        T = np.array([[_te_frac(data, m, fi) for m in range(num_modes)] for fi in range(npts)])
        pc = pump_curves(N, T, fc)
        te0, tm0, m_te0, m_tm0 = pc["te0"], pc["tm0"], pc["m_te0"], pc["m_tm0"]
        y = data.Ey.coords["y"].values
        z = data.Ey.coords["z"].values

        def mode_numbers(m):
            """loss (dB/cm), A_eff (µm²) and core power fraction of mode m at the pump."""
            if m is None:
                return None, None, None
            k = float(np.real(data.k_eff.isel(f=fc, mode_index=m)))       # Im(n) lives in k_eff
            loss = 10 * np.log10(np.e) * 4 * np.pi * abs(k) / (wl0 * 1e-4)
            E2 = np.squeeze(sum(np.abs(getattr(data, c).isel(mode_index=m, f=fc).values) ** 2
                                for c in ("Ex", "Ey", "Ez")))
            if E2.ndim != 2:
                return float(loss), float("nan"), float("nan")
            dA = np.outer(np.gradient(y), np.gradient(z)).reshape(E2.shape)
            Y, Z = np.meshgrid(y, z, indexing="ij")
            from tarang.geometries import sidewall as sw
            wb, wt = sw.core_widths(width, height, sidewall_deg, sidewall_ref)
            half = (wb + (wt - wb) * np.clip(Z / height, 0.0, 1.0)) / 2   # a trapezoid's half-width
            in_core = (np.abs(Y) <= half) & (Z >= 0) & (Z <= height)
            return (float(loss), float(np.sum(E2 * dA) ** 2 / np.sum(E2 ** 2 * dA)),
                    float(np.sum(E2 * dA * in_core) / np.sum(E2 * dA)))

        modes = sorted(((float(np.real(data.n_eff.isel(f=fc, mode_index=m))),
                         _te_frac(data, m, fc), _family(data, m, fc)) for m in range(num_modes)),
                       key=lambda t: -t[0])
        return dict(te0=np.array(te0), tm0=np.array(tm0), te_nums=mode_numbers(m_te0),
                    tm_nums=mode_numbers(m_tm0), modes=modes,
                    mix_te0=pc["mix_te0"], mix_tm0=pc["mix_tm0"])

    sides = [once(o) for o in snap_offsets(snap, snap_sides)]

    def mean(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return None
        return float(np.mean(vals))

    te0 = np.mean([s["te0"] for s in sides], axis=0)
    tm0 = np.mean([s["tm0"] for s in sides], axis=0)
    loss_db_cm, aeff, gamma_core = (mean([s["te_nums"][i] for s in sides]) for i in range(3))
    loss_tm, aeff_tm, gamma_tm = (mean([s["tm_nums"][i] for s in sides]) for i in range(3))
    raw_modes = _pair_modes([s["modes"] for s in sides])
    D_te, b2_te, ng_te, res_te = dispersion_from_neff(wls, te0, wl0)
    D_tm, b2_tm, ng_tm, res_tm = dispersion_from_neff(wls, tm0, wl0)
    split = None
    if len(sides) == 2:
        fits = [(dispersion_from_neff(wls, s["te0"], wl0), dispersion_from_neff(wls, s["tm0"], wl0))
                for s in sides]
        split = dict(offsets_um=list(snap_offsets(snap, snap_sides)),
                     D_TE0=[round(f[0][0], 2) for f in fits], ng_TE0=[round(f[0][2], 5) for f in fits],
                     D_TM0=[round(f[1][0], 2) for f in fits], ng_TM0=[round(f[1][2], 5) for f in fits],
                     neff_TE0=[round(float(s["te0"][fc]), 6) for s in sides])

    n_sub = n_of(medium_for(substrate, lo, hi), wl0)
    n_top = 1.0 if is_air(cladding) else n_of(medium_for(cladding, lo, hi), wl0)
    n_cut = max(n_sub, n_top)
    n_slab = None
    if profile is not None and not profile.is_default:      # a rib: the slab beside it
        args = (n_of(medium_for(core, lo, hi), wl0), n_sub, n_top, wl0)
        n_slab = profile.slab_index(*args)
        if n_slab is not None:
            n_cut = max(n_cut, profile.lateral_cutoff(*args))
    modes = []
    for n, tf, fam, both in raw_modes:
        d = dict(neff=round(n, 5), te_frac=round(tf, 3), pol=_pol(tf), family=fam,
                 guided=bool(n > n_cut), guided_margin=bool(n > n_cut + margin))
        if not both:
            d["one_side"] = True          # found on one snapping side only (near its cutoff)
        modes.append(d)
    modes.sort(key=lambda d: -d["neff"])
    te_like = [d for d in modes if d["te_frac"] >= 0.5]
    tm_like = [d for d in modes if d["te_frac"] < 0.5]
    rec = dict(
        H=round(height, 4), W=round(width, 4), wl0=wl0, steps=steps, snap=bool(snap),
        snap_sides=(int(snap_sides) if snap else 1), snap_split=split,
        core=core, substrate=substrate, cladding=(None if is_air(cladding) else cladding),
        box=box, n_shift=n_shift, n_cut=round(n_cut, 5), margin=margin,
        si_handle=si_handle, pml=pml, bend_radius=bend_radius,
        sidewall_deg=float(sidewall_deg), sidewall_ref=str(sidewall_ref),
        snap_walls=(SNAP_WALLS if snap and abs(float(sidewall_deg) - 90.0) > 1e-9 else None),
        ng_TE0_fine=float(ng_te), ng_TM0_fine=float(ng_tm),
        loss_TE0_dB_cm=float(loss_db_cm), Aeff_TE0_um2=round(aeff, 4),
        Gamma_TE0=round(gamma_core, 4),
        loss_TM0_dB_cm=loss_tm, Aeff_TM0_um2=None if aeff_tm is None else round(aeff_tm, 4),
        Gamma_TM0=None if gamma_tm is None else round(gamma_tm, 4),
        D_TE0=round(D_te, 2), beta2_TE0=round(b2_te, 2), ng_TE0=round(ng_te, 4),
        D_TM0=round(D_tm, 2), beta2_TM0=round(b2_tm, 2), ng_TM0=round(ng_tm, 4),
        fit_resid_TE0=res_te, fit_resid_TM0=res_tm,
        # the pump modes' largest polarisation mixture across the band (0 pure, 0.5 an even
        # TE/TM mixture): above HYBRID_MIX the mode is hybrid and its dispersion follows one
        # branch of an anticrossing, sensitive to small changes of the geometry
        mix_TE0=max((s["mix_te0"] for s in sides if s["mix_te0"] is not None), default=None),
        mix_TM0=max((s["mix_tm0"] for s in sides if s["mix_tm0"] is not None), default=None),
        neff_TE=[d["neff"] for d in te_like], neff_TM=[d["neff"] for d in tm_like],
        hybrid_TE=[d["pol"] == "hybrid" for d in te_like],
        hybrid_TM=[d["pol"] == "hybrid" for d in tm_like],
        guided_TE=sum(1 for d in te_like if d["guided"]),
        guided_TM=sum(1 for d in tm_like if d["guided"]),
        guided_TE_margin=sum(1 for d in te_like if d["guided_margin"]),
        guided_TM_margin=sum(1 for d in tm_like if d["guided_margin"]),
        guided_counts_valid=not bent,
        guided_total=sum(1 for d in modes if d["guided"]),
        guided_families=[d["family"] for d in modes if d["guided"]],
        guided_one_side=[d["family"] for d in modes if d["guided"] and d.get("one_side")],
        te0_gap_to_next=(round(te_like[0]["neff"] - te_like[1]["neff"], 5)
                         if len(te_like) > 1 else None),
        tm0_gap_to_next=(round(tm_like[0]["neff"] - tm_like[1]["neff"], 5)
                         if len(tm_like) > 1 else None),
        modes=modes,
    )
    if profile is not None and not profile.is_default:
        rec["profile"] = profile.record()           # plain strips: records as before
        if n_slab is not None:
            rec["n_slab_TE"] = round(n_slab, 5)     # a rib: n_cut = this + SLAB_TOL
    return rec
