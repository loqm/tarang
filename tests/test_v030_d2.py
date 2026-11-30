"""v0.3.0 delivery 2: uniaxial crystals (LiNbO3, AlN, 4H-SiC, sapphire) with the optic axis
along a chip axis, SU-8, and the crystal settings of a design."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MEDIA = ROOT / "tarang" / "media"
CRYSTALS = ("linbo3", "aln", "sic_4h", "sapphire")


# ---- the registry ----------------------------------------------------------------------- #
def test_crystals_have_two_tables_and_a_registry_entry():
    from tarang.media import crystal, materials
    database = json.loads((MEDIA / "media.json").read_text(encoding="utf-8"))
    attrs = (ROOT / ".gitattributes").read_text(encoding="utf-8")
    for k in CRYSTALS:
        assert set(database[k]) == {"o", "e"}, k
        for rel in database[k].values():
            assert (MEDIA / rel).is_file(), rel
            assert f"tarang/media/{rel} -text" in attrs, rel
        assert crystal.is_crystal(k) and crystal.is_crystal(f"{k}@z")
        assert materials.info(k).anisotropy == "uniaxial"
        assert materials.info(f"{k}@z").key == k
    assert not crystal.is_crystal("si3n4") and not crystal.is_crystal("my_film.csv")
    assert materials.info("su8") is not None and (MEDIA / database["su8"]).is_file()


@pytest.mark.parametrize("key, n_o, n_e", [("linbo3", 2.2111, 2.1376), ("aln", 2.1199, 2.1602),
                                           ("sic_4h", 2.5644, 2.6087),
                                           ("sapphire", 1.7462, 1.7384)])
def test_ordinary_and_extraordinary_index_at_1550(key, n_o, n_e):
    from tarang.media import materials
    assert materials.table_index(key, 1.55) == pytest.approx(n_o, abs=2e-4)
    assert materials.table_index(key, 1.55, "o") == pytest.approx(n_o, abs=2e-4)
    assert materials.table_index(key, 1.55, "e") == pytest.approx(n_e, abs=2e-4)


def test_su8_index():
    from tarang.media import materials
    assert materials.table_index("su8", 1.55) == pytest.approx(1.5552, abs=2e-4)


# ---- orientation ------------------------------------------------------------------------- #
@pytest.mark.parametrize("cut, prop, axes", [
    ("z", None, ("o", "o", "e")), ("z", "x", ("o", "o", "e")),
    ("x", "y", ("o", "e", "o")), ("x", "z", ("e", "o", "o")),
    ("y", "x", ("o", "e", "o")), ("y", "z", ("e", "o", "o"))])
def test_which_index_each_simulation_axis_sees(cut, prop, axes):
    from tarang.media import crystal
    assert crystal.sim_axes(cut, prop) == axes


@pytest.mark.parametrize("key, says", [("linbo3", "give its orientation"),
                                       ("linbo3@x", "travels along"),
                                       ("linbo3@x/x", "is not one of them"),
                                       ("linbo3@q", "crystal cut 'q'")])
def test_a_missing_or_bad_orientation_is_refused(key, says):
    from tarang.media import crystal
    with pytest.raises(ValueError, match=says):
        crystal.split(key)


def test_oriented_keys():
    from tarang.media import crystal
    assert crystal.oriented("LiNbO3", "z") == "linbo3@z"
    assert crystal.oriented("linbo3", "x", "y") == "linbo3@x/y"
    assert crystal.oriented("si3n4", "z") == "si3n4"                  # not a crystal: as it is
    assert crystal.split("linbo3@z/x") == ("linbo3", "z", None)       # z-cut: any direction


def test_rings_and_bends_only_in_z_cut():
    from tarang.media import crystal
    assert crystal.check("linbo3@z", bent=True)[0] == "info"
    assert crystal.check("linbo3@x/y", bent=False)[0] == "info"
    level, msg = crystal.check("linbo3@x/y", bent=True)
    assert level == "error" and "an x-cut ring or bend" in msg
    assert crystal.check("si3n4", bent=True) == ("ok", "")
    assert "TE modes see mostly n_e" in crystal.describe("linbo3@x/y")
    assert "TE modes see mostly n_o" in crystal.describe("linbo3@z")


def test_a_bent_x_cut_solve_is_refused_before_anything_is_built():
    from tarang.waveguide.dispersion_mapping import broadband, core
    with pytest.raises(ValueError, match="x-cut ring or bend"):
        core.solve_point(0.6, 1.6, core="linbo3@x/y", bend_radius=80.0)
    with pytest.raises(ValueError, match="x-cut ring or bend"):
        broadband.solve_profile(0.6, 1.6, 1.4, 1.7, 4, 12, 80.0,
                                mat=dict(core="linbo3@x/y", substrate="sio2"))


# ---- media ------------------------------------------------------------------------------- #
def test_a_crystal_medium_is_anisotropic_with_each_axis_fitted_alone():
    import numpy as np
    import tidy3d as td
    from tarang.media import get_medium
    from tarang.media.medium_helper import _material_path, index_of
    f = td.C_0 / 1.55
    m = get_medium("linbo3@x/y", wl_range=(1.4, 1.7))
    assert isinstance(m, td.AnisotropicMedium)
    o = get_medium(str(_material_path("linbo3", "o")), wl_range=(1.4, 1.7))
    e = get_medium(str(_material_path("linbo3", "e")), wl_range=(1.4, 1.7))
    xx, yy, zz = (float(np.real(np.sqrt(v))) for v in m.eps_diagonal(f))
    assert (xx, yy, zz) == pytest.approx((index_of(o, f), index_of(e, f), index_of(o, f)))
    assert index_of(m, f) == pytest.approx(max(xx, yy, zz))
    with pytest.raises(ValueError, match="give its orientation"):
        get_medium("linbo3", wl_range=(1.4, 1.7))


def test_the_index_helper_is_unchanged_for_isotropic_media():
    import numpy as np
    import tidy3d as td
    from tarang.media.medium_helper import index_of
    med = td.Medium(permittivity=4.0)
    assert index_of(med, td.C_0 / 1.55) == float(np.real(np.sqrt(med.eps_model(td.C_0 / 1.55))))


@pytest.mark.slow
def test_equal_tables_give_the_isotropic_result(monkeypatch):
    """A 'crystal' whose two tables are the same file solves exactly like that material."""
    from tarang.media import medium_helper
    from tarang.waveguide.dispersion_mapping import core
    db = dict(medium_helper._media_database())
    db["fakecrystal"] = {"o": db["si3n4"], "e": db["si3n4"]}
    monkeypatch.setattr(medium_helper, "MEDIA_DB", db)
    core.medium.cache_clear()
    kw = dict(wl0=1.55, steps=12, npts=5, substrate="sio2", box=2.0)
    iso = core.solve_point(0.7, 1.4, core="si3n4", **kw)
    uni = core.solve_point(0.7, 1.4, core="fakecrystal@z", **kw)
    core.medium.cache_clear()
    assert uni["ng_TE0"] == pytest.approx(iso["ng_TE0"], rel=1e-9)
    assert uni["D_TE0"] == pytest.approx(iso["D_TE0"], rel=1e-6)


@pytest.mark.slow
def test_the_polarisation_sees_the_right_axis():
    """z-cut: TE sees n_o (higher in LiNbO3); x-cut along y: TE sees n_e, TM sees n_o."""
    from tarang.waveguide.dispersion_mapping import core
    kw = dict(wl0=1.55, steps=14, npts=5, substrate="sio2", box=2.0)
    z = core.solve_point(0.6, 1.6, core="linbo3@z", **kw)
    x = core.solve_point(0.6, 1.6, core="linbo3@x/y", **kw)
    assert z["ng_TE0"] > x["ng_TE0"]
    assert x["ng_TM0"] > z["ng_TM0"]


# ---- the design settings ----------------------------------------------------------------- #
def _cfg(core="linbo3", cut="", box="sio2"):
    from tarang.design.config import DesignConfig
    cfg = DesignConfig.load(ROOT / "examples" / "design_sin1550.toml")
    cfg.materials.core, cfg.materials.box, cfg.stack.crystal_cut = core, box, cut
    return cfg


def test_a_crystal_needs_its_cut_and_a_ring_needs_z():
    from tarang.design.config import implausible
    assert "set [stack] crystal_cut" in implausible(_cfg(cut=""))["stack.crystal_cut"]
    assert "stack.crystal_cut" not in implausible(_cfg(cut="z"))
    assert "ring is not supported" in implausible(_cfg(cut="x"))["stack.crystal_cut"]
    assert "stack.crystal_cut" not in implausible(_cfg(core="si3n4", cut=""))
    bad = implausible(_cfg(core="aln", box="sapphire", cut=""))["stack.crystal_cut"]
    assert "aln, sapphire" in bad


def test_material_keys_of_a_design():
    from tarang.design.config import crystals_in, material_key
    cfg = _cfg(core="aln", box="sapphire", cut="z")
    assert material_key(cfg, "aln") == "aln@z"
    assert material_key(cfg, "sapphire") == "sapphire@z"
    assert material_key(cfg, "sio2") == "sio2"
    assert material_key(cfg, "air") == "air"
    assert crystals_in(cfg) == ["aln", "sapphire"]
    assert material_key(_cfg(cut=""), "linbo3") == "linbo3"         # refused later, clearly


def test_the_run_context_passes_oriented_keys(tmp_path):
    from tarang.design.stages import Context
    from tarang.design.ui import Prompter
    ctx = Context(_cfg(cut="z"), Prompter(interactive=False), tmp_path)
    args = ctx.stack_args()
    assert args[args.index("--core") + 1] == "linbo3@z"
    assert args[args.index("--substrate") + 1] == "sio2"
    assert ctx.key("linbo3") == "linbo3@z"


def test_the_cut_enters_the_keys_only_with_a_crystal():
    from tarang.design.stages import settings_key
    sin, sin_z = _cfg(core="si3n4"), _cfg(core="si3n4", cut="z")
    for stage in ("materials", "cross_section", "report"):
        assert settings_key(sin, stage) == settings_key(sin_z, stage)
    assert settings_key(_cfg(cut="z"), "materials") != settings_key(_cfg(cut="x"), "materials")


def test_material_checks_say_what_a_crystal_sees():
    from tarang.design import material_checks
    rows = material_checks.run_checks(_cfg(cut="z"), (1.45, 1.65))
    note = [r for r in rows if r["check"] == "crystal"]
    assert note and "TE modes see mostly n_o" in note[0]["message"]
    assert "not modelled" in note[0]["message"]


# ---- the GUI ----------------------------------------------------------------------------- #
def test_gui_writes_z_for_a_new_crystal_and_explains_the_cut():
    from tarang.gui import wizard as wz
    cfg = _cfg(core="si3n4")
    values = {"materials.core": "linbo3"}
    wz.apply_crystal_default(cfg, values)
    assert values["stack.crystal_cut"] == "z"
    values = {"materials.core": "si3n4"}
    wz.apply_crystal_default(cfg, values)
    assert "stack.crystal_cut" not in values
    level, msg = wz.crystal_notice(["linbo3"], "x")
    assert level == "error" and "x-cut ring is not supported" in msg
    level, msg = wz.crystal_notice(["linbo3"], "z")
    assert level == "info" and "TE modes see mostly n_o" in msg
    assert "n_o = 2.2111, n_e = 2.1376" in wz.material_caption("linbo3", 1.55)
    assert wz.FIELD_WHEN["stack.crystal_cut"](_cfg(cut="z"))
    assert not wz.FIELD_WHEN["stack.crystal_cut"](_cfg(core="si3n4"))


# ---- the pump mode is followed across the band, not re-picked at each wavelength ---------- #
# One snapping side of x-cut LiNbO3 along z, 1.85 x 0.6 um, 170 nm slab, 60 deg walls, SU-8 top,
# core index +0.01, 1.45-1.65 um (the literature row fergestad2023_TM_w1850's band solve): TM00
# (mode 2) hybridises with TE10 (mode 1) and both TE fractions cross 0.5 inside the band.
_HYB_NEFF = [[2.05301, 1.98320, 1.97639, 1.91496], [2.04786, 1.97590, 1.96880, 1.90552],
             [2.04272, 1.96860, 1.96120, 1.89608], [2.03759, 1.96130, 1.95360, 1.88665],
             [2.03247, 1.95401, 1.94600, 1.87721], [2.02735, 1.94672, 1.93840, 1.86778],
             [2.02224, 1.93944, 1.93080, 1.85837], [2.01714, 1.93218, 1.92321, 1.84897],
             [2.01204, 1.92492, 1.91563, 1.83960]]
_HYB_TE = [[1.00, 0.53, 0.48, 0.05], [1.00, 0.53, 0.49, 0.05], [1.00, 0.52, 0.49, 0.05],
           [1.00, 0.52, 0.495, 0.06], [1.00, 0.51, 0.50, 0.06], [1.00, 0.50, 0.51, 0.06],
           [1.00, 0.49, 0.52, 0.06], [1.00, 0.48, 0.53, 0.06], [1.00, 0.47, 0.54, 0.06]]


def test_a_hybrid_pump_mode_is_followed_not_re_picked():
    import numpy as np
    from tarang.waveguide.dispersion_mapping import core
    N, T = np.array(_HYB_NEFF), np.array(_HYB_TE)
    wls = np.linspace(1.45, 1.65, 9)
    # the old pick (highest TM-like mode at each wavelength) jumps from mode 2 to mode 1
    old = [max(N[f, m] for m in range(4) if T[f, m] <= 0.5) for f in range(9)]
    assert abs(core.dispersion_from_neff(wls, np.array(old), 1.55)[1]) > 1e4
    pc = core.pump_curves(N, T, 4)
    # TM00 is the upper branch of the TM00-TE10 pair (TE fraction 0.51 at the pump, below 0.6),
    # followed as mode 1 across the band
    assert (pc["m_te0"], pc["m_tm0"]) == (0, 1)
    assert np.array_equal(pc["tm0"], N[:, 1]) and np.array_equal(pc["te0"], N[:, 0])
    D, beta2, ng, resid = core.dispersion_from_neff(wls, pc["tm0"], 1.55)
    assert 0 < beta2 < 1000 and resid < 1e-4          # smooth: a few hundred fs^2/mm at most
    assert pc["mix_tm0"] > core.HYBRID_MIX >= pc["mix_te0"]


def test_pure_modes_give_the_same_curves_as_before():
    """Away from any hybridisation, following the pump mode is exactly the old pick."""
    import numpy as np
    from tarang.waveguide.dispersion_mapping import core
    N = np.array([[2.0 - 0.01 * f, 1.95 - 0.012 * f, 1.90 - 0.011 * f] for f in range(5)])
    T = np.array([[0.98, 0.03, 0.97]] * 5)
    pc = core.pump_curves(N, T, 2)
    assert np.array_equal(pc["te0"], N[:, 0]) and np.array_equal(pc["tm0"], N[:, 1])
    assert pc["mix_te0"] == 0.02 and pc["mix_tm0"] == 0.03


def test_the_literature_comparison_flags_a_hybrid_pump_mode():
    import sys
    sys.path.insert(0, str(ROOT / "validation" / "literature"))
    import compare
    assert compare._hybrid([0.1, None, 0.47]) == dict(pump_mix=0.47, hybrid=True)
    assert compare._hybrid([0.02, 0.05]) == dict(pump_mix=0.05, hybrid=False)
    assert compare._hybrid([None]) == {}
    assert "hybrid" in compare._fmt_result(dict(quantity="GVD beta2 (fs^2/mm)", tarang=160.0,
                                                difference_percent=30.0, band=[150.0, 200.0],
                                                pump_mix=0.47, hybrid=True))


def _rows(N, T, share=None, aeff=1.0):
    """broadband tables [(n_eff, te_frac, core share, A_eff)] from n_eff and TE-fraction arrays"""
    return [[(N[i][m], T[i][m], 0.9 if share is None else share[i][m], aeff)
             for m in range(len(N[i]))] for i in range(len(N))]


def test_broadband_follows_a_hybrid_pump_mode():
    from tarang.waveguide.dispersion_mapping import broadband as bb
    from tarang.waveguide.dispersion_mapping import core
    assert bb.HYBRID_MIX == core.HYBRID_MIX
    pick = bb.follow_pump(_rows(_HYB_NEFF, _HYB_TE), 4, te=False)
    assert [p[0] for p in pick] == [r[1] for r in _HYB_NEFF]             # the upper branch throughout
    # the old pick (highest mode with a TE fraction at or below 0.5 at each wavelength) jumped
    old = [max(c for c in row if c[1] <= 0.5) for row in _rows(_HYB_NEFF, _HYB_TE)]
    assert {r[1] == o[0] for r, o in zip(_HYB_NEFF, old)} == {True, False}


def test_broadband_keeps_the_polarisation_through_a_crossing_of_pure_modes():
    """TE00 and TM00 cross (they do not couple): the TE00 curve stays TE."""
    from tarang.waveguide.dispersion_mapping import broadband as bb
    N = [[1.90 - 0.010 * i, 1.88 - 0.006 * i] for i in range(9)]        # cross between 4 and 5
    T = [[0.98, 0.02]] * 9
    pick = bb.follow_pump(_rows(N, T), 0, te=True)
    assert all(p[1] > 0.9 for p in pick) and [p[0] for p in pick] == [r[0] for r in N]


def test_broadband_never_follows_a_slab_mode_and_matches_the_old_pick_for_pure_modes():
    from tarang.waveguide.dispersion_mapping import broadband as bb
    N = [[1.95 - 0.01 * i, 1.97 - 0.01 * i, 1.85 - 0.01 * i] for i in range(7)]  # 1: a slab mode
    T = [[0.97, 0.96, 0.03]] * 7
    share = [[0.8, 0.05, 0.75]] * 7
    rows = _rows(N, T, share)
    pick = bb.follow_pump(rows, 3, te=True)
    assert [p[0] for p in pick] == [r[0] for r in N]
    assert pick == [bb._fundamental(row, te=True) for row in rows]


def test_tidy3d_is_limited_to_the_tested_release():
    """Tidy3D 2.13 solves bent modes locally only with tidy3d-extras: TARANG stays on 2.12."""
    import tomllib
    deps = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["dependencies"]
    t3d = [d for d in deps if d.split(">")[0].split("<")[0].split("=")[0].strip() == "tidy3d"]
    assert t3d == ["tidy3d>=2.12,<2.13"]
