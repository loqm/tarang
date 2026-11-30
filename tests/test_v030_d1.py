"""v0.3.0, delivery 1: gamma in the n2's source convention, the material library, fibre
presets for the MFD, the Damascene trench and the literature comparison on any material."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


# ---- the material registry ----------------------------------------------------------------- #
def test_every_entry_records_its_n2_convention():
    from tarang.media import materials
    for k in materials.known():
        inf = materials.info(k)
        assert inf.n2_convention in ("",) + materials.N2_CONVENTIONS, k
        if inf.n2_m2_w and k != "air":
            assert inf.n2_convention, f"{k}: an n2 without its area convention"
            assert inf.n2_convention_basis.split(":")[0] in {"stated", "assumed"}, k


def test_the_gap_calibration_is_the_paper_s_waveguide():
    from tarang.media import materials
    cal = materials.info("gap").n2_calibration
    assert cal["gamma_per_W_m"] == 240.0 and cal["gamma_uncertainty_per_W_m"] == 60.0
    w = cal["waveguide"]
    assert (w["height_um"], w["width_um"], w["box_um"], w["cladding"]) == (0.3, 0.5, 2.0, "air")


def test_a_bad_convention_is_refused(tmp_path, monkeypatch):
    from tarang.media import materials
    data = json.loads(materials.REGISTRY_FILE.read_text(encoding="utf-8"))
    data["gap"]["n2_convention"] = "scalar"
    f = tmp_path / "materials.json"
    f.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(materials, "REGISTRY_FILE", f)
    materials._registry.cache_clear()
    try:
        with pytest.raises(ValueError, match="n2_convention"):
            materials.known()
    finally:
        materials._registry.cache_clear()


NEW = {"si3n4_pecvd": 1.990, "tio2_ald": 2.281, "al2o3_ald": 1.646, "hfo2": 2.052,
       "as2s3": 2.437, "ingap": 3.105}


@pytest.mark.parametrize("key,n1550", sorted(NEW.items()))
def test_new_materials_have_tables_and_entries(key, n1550):
    from tarang.media import materials
    from tarang.media.medium_helper import _material_path
    assert key in materials.known()
    p = Path(_material_path(key))
    assert p.exists()
    assert materials.table_index(key, 1.55) == pytest.approx(n1550, abs=2e-3)
    attrs = (ROOT / ".gitattributes").read_text(encoding="utf-8")
    assert f"tarang/media/data/{p.name} -text" in attrs      # stored byte for byte
    assert p.name in (ROOT / "tarang" / "media" / "data" / "SOURCES.md").read_text(encoding="utf-8")


def test_new_materials_fit_at_1550():
    pytest.importorskip("tidy3d")
    import numpy as np
    import tidy3d as td
    from tarang.media import materials
    from tarang.media.medium_helper import get_medium
    for key in NEW:
        m = get_medium(key, wl_range=(1.45, 1.65))
        for wl in (1.45, 1.55, 1.65):
            n = float(np.real(np.sqrt(m.eps_model(td.C_0 / wl))))
            assert n == pytest.approx(materials.table_index(key, wl), abs=2e-4), key


# ---- gamma under the three models ----------------------------------------------------------- #
OV = dict(G_per_m3={"core": 6.0e18, "box": 5.0e16, "cladding": 0.0}, aeff_um2=0.80,
          areas_um2={"all_field": 0.80, "transverse": 0.70, "poynting": 0.60})
N2 = {"core": 2.4e-19, "box": 2.6e-20, "cladding": 0.0}


def test_the_three_models():
    from tarang.design import gamma as gm
    g = gm.compute(OV, N2, 1.55, "transverse")
    assert g["source"] == pytest.approx(2 * math.pi * 2.4e-19 / (1.55e-6 * 0.70e-12))
    assert g["core"] == pytest.approx(2 * math.pi * 2.4e-19 / (1.55e-6 * 0.80e-12))
    assert g["vectorial"] == pytest.approx(2.4e-19 * 6.0e18 + 2.6e-20 * 5.0e16)
    assert g["spread"] == pytest.approx(abs(g["vectorial"] - g["source"]) / g["source"])
    assert gm.compute(OV, N2, 1.55, "all-field")["source"] == pytest.approx(g["core"])
    assert gm.compute(OV, N2, 1.55, "bulk")["source"] == pytest.approx(g["vectorial"])
    with pytest.raises(ValueError):
        gm.compute(OV, N2, 1.55, "scalar")
    with pytest.raises(ValueError, match="no 'transverse' area"):
        gm.compute(dict(OV, areas_um2={"all_field": 0.8}), N2, 1.55, "transverse")


def test_recalibration_returns_the_measured_gamma_in_the_source_waveguide():
    """In the calibration waveguide itself the recalibrated vectorial gamma is the measured
    one, whatever the overlaps; elsewhere it scales with the vectorial overlap."""
    from tarang.design import gamma as gm
    g = gm.compute(OV, N2, 1.55, "transverse", cal_G=OV["G_per_m3"],
                   cal_n2_others={"box": 2.6e-20, "cladding": 0.0}, cal_gamma=240.0)
    assert g["vectorial_recalibrated"] == pytest.approx(240.0)
    other = dict(OV, G_per_m3={"core": 3.0e18, "box": 5.0e16, "cladding": 0.0})
    h = gm.compute(other, N2, 1.55, "transverse", cal_G=OV["G_per_m3"],
                   cal_n2_others={"box": 2.6e-20, "cladding": 0.0}, cal_gamma=240.0)
    n2c = (240.0 - 2.6e-20 * 5.0e16) / 6.0e18
    assert h["vectorial_recalibrated"] == pytest.approx(n2c * 3.0e18 + 2.6e-20 * 5.0e16)
    assert h["spread_against"] == "vectorial_recalibrated"


def test_gap_areas_and_source_gamma_match_the_paper():
    """Wilson et al. 2020: A_eff about 0.2 um^2 in their definition, gamma 240 +/- 60 /(W m)
    measured; TARANG's transverse area of the 300 x 500 nm guide gives gamma inside that,
    the vectorial overlap with the same n2 does not (it counts the enhancement twice)."""
    pytest.importorskip("tidy3d")
    from tarang.design import gamma as gm
    from tarang.waveguide.dispersion_mapping import nonlinear as nl
    ov = nl.overlaps(0.3, 0.5, wl0=1.55, steps=40, box=2.0, core="gap", substrate="sio2",
                     cladding=None, snap=True, snap_sides=1)
    a = ov["areas_um2"]
    assert a["transverse"] == pytest.approx(0.2, rel=0.10)
    assert a["all_field"] > 1.2 * a["transverse"]
    g = gm.compute(ov, {"core": 1.1e-17, "box": 2.6e-20, "cladding": 0.0}, 1.55, "transverse")
    assert 180 <= g["source"] <= 300
    assert g["vectorial"] > 300


def _ctx(tmp_path):
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from test_phase12 import _broadband, _ctx as ctx12
    ctx = ctx12(tmp_path)
    _broadband(ctx)
    return ctx


def test_lle_inputs_carry_every_model_and_the_convention(tmp_path, monkeypatch):
    from tarang.design import lle
    from tarang.waveguide.dispersion_mapping import nonlinear as nl
    monkeypatch.setattr(nl, "overlaps", lambda H, W, **kw: dict(
        mode="TE00", wl0=kw["wl0"], materials={"core": "si3n4", "box": "sio2", "cladding": "air"},
        G_per_m3=OV["G_per_m3"], aeff_um2=0.8, areas_um2=OV["areas_um2"], n_eff=1.75, sides=2))
    ctx = _ctx(tmp_path)
    r = lle.export(ctx)
    data = json.loads((ctx.out / "lle" / "lle_inputs.json").read_text(encoding="utf-8"))
    gms = data["gamma_models"]
    assert data["gamma_model"] == "source"
    assert data["gamma_per_W_m"] == pytest.approx(gms["source"])
    assert gms["n2_convention"] == "transverse" and gms["n2_convention_basis"].startswith("assumed")
    assert gms["vectorial_recalibrated"] is None            # si3n4 has no calibration point
    assert r["gamma_models"]["spread"] == pytest.approx(gms["spread"])
    # the threshold scales as 1 / gamma
    ctx.cfg.assumptions.gamma_model = "vectorial"
    v = json.loads(Path(lle.export(ctx)["files"][0]).read_text(encoding="utf-8"))
    assert data["coupling"]["critical"]["threshold_W"] == pytest.approx(
        v["coupling"]["critical"]["threshold_W"] * gms["vectorial"] / gms["source"])


def test_your_n2_convention_is_used(tmp_path, monkeypatch):
    from tarang.design import assumptions as asm
    from tarang.design.config import DesignConfig, implausible
    c = DesignConfig()
    assert asm.n2_convention(c)[0] == "transverse"
    c.assumptions.n2_m2_w = 3e-19                        # your own n2: transverse assumed
    conv, basis = asm.n2_convention(c)
    assert conv == "transverse" and basis.startswith("assumed")
    c.assumptions.n2_convention = "bulk"
    assert asm.n2_convention(c) == ("bulk", asm.OWN_VALUE)
    c.assumptions.n2_convention = "scalar"
    assert "assumptions.n2_convention" in implausible(c)


def test_keys_change_only_from_the_layout_on():
    """The gamma model and the n2 convention enter the layout stage (local, free) and those
    after it; nothing before."""
    from tarang.design.config import DesignConfig
    from tarang.design.stages import settings_key
    a, b = DesignConfig(), DesignConfig()
    b.assumptions.n2_convention = "all-field"
    for stage in ("materials", "cross_section", "ring", "gap", "grating", "focus"):
        assert settings_key(a, stage) == settings_key(b, stage)
    assert settings_key(a, "layout") != settings_key(b, "layout")


# ---- fibre presets ------------------------------------------------------------------------- #
def test_fibre_presets_and_notes():
    from tarang.design import fibres
    m = fibres.mfd_for("SMF-28 Ultra", 1.55)
    assert (m["mfd_um"], m["tolerance_um"], m["exact"], m["in_range"]) == (10.4, 0.5, True, True)
    m = fibres.mfd_for("780HP", 0.78)
    assert m["mfd_um"] == 5.0 and not m["exact"] and m["in_range"]
    assert "850 nm" in fibres.note("780HP", 0.78)
    assert fibres.mfd_for("HI 1060", 1.064)["exact"]          # within 1 %
    assert "outside" in fibres.note("780HP", 1.55)
    assert fibres.names_for(0.78)[0] == "780HP"
    with pytest.raises(ValueError):
        fibres.preset("SMF-29")


def test_mfd_source_label():
    from tarang.design import assumptions as asm
    from tarang.design.config import DesignConfig
    c = DesignConfig()                                       # untouched default at 1550 nm
    assert asm.mfd_source(c)[0] == asm.MFD_SOURCE
    c.grating.mfd_um = 9.0                                   # the fix: no longer SMF-28
    assert asm.mfd_source(c)[0] == asm.OWN_VALUE
    c.grating.fiber, c.grating.mfd_um = "SMF-28 Ultra", 10.4
    assert asm.mfd_source(c)[0].startswith("Corning SMF-28 Ultra")
    c.grating.mfd_um = 10.0
    src, note = asm.mfd_source(c)
    assert src == asm.OWN_VALUE and "differs" in note
    c = DesignConfig()
    c.run.wavelength_um = 0.78                               # default MFD at 780 nm: flagged
    assert "choose your fibre" in asm.mfd_source(c)[1]


def test_choosing_a_fibre_sets_its_mfd_and_keeps_keys(tmp_path):
    from tarang.design.config import DesignConfig, implausible
    from tarang.design.stages import settings_key
    from tarang.gui import wizard as wz
    c = DesignConfig()
    c.run.wavelength_um = 0.78
    vals = {"grating.fiber": "780HP"}
    wz.apply_fibre_presets(c, vals)
    assert vals["grating.mfd_um"] == 5.0
    vals = {"grating.fiber": "780HP", "grating.mfd_um": 4.6}     # typed by hand: kept
    wz.apply_fibre_presets(c, vals)
    assert vals["grating.mfd_um"] == 4.6
    vals = {"edge.fiber": "780HP"}
    wz.apply_fibre_presets(c, vals)
    assert (vals["edge.fiber_mfd_um"], vals["edge.mfd_tolerance_um"]) == (5.0, 0.5)
    a, b = DesignConfig(), DesignConfig()
    b.grating.fiber, b.edge.fiber = "SMF-28 Ultra", "SMF-28 Ultra"
    for stage in ("grating", "edge", "layout", "report"):
        assert settings_key(a, stage) == settings_key(b, stage)
    b.grating.fiber = "SMF-29"
    assert "grating.fiber" in implausible(b)


def test_examples_name_their_fibre():
    from tarang.design import assumptions as asm
    from tarang.design.config import DesignConfig
    for f in sorted((ROOT / "examples").glob("design_*.toml")):
        c = DesignConfig.load(f)
        assert c.grating.fiber, f.name
        assert asm.mfd_source(c)[0] != asm.OWN_VALUE, f.name


# ---- the Damascene trench ------------------------------------------------------------------ #
def test_damascene_profile_builds_and_is_checked():
    pytest.importorskip("tidy3d")
    import numpy as np
    import tidy3d as td
    from tarang.waveguide.dispersion_mapping import core
    from tarang.waveguide.dispersion_mapping.profile import Profile, as_args
    p = Profile(trench=True)
    assert not p.is_default and "Damascene" in p.label() and as_args(p) == ["--trench"]
    with pytest.raises(ValueError, match="Damascene"):
        Profile(trench=True, slab_um=0.1).check(1.0, 0.7, 4.0)
    sim = core.build_sim(0.75, 1.58, wl0=1.55, steps=20, snap=True, profile=p)
    f = td.C_0 / 1.55

    def eps(y, z):
        return float(np.real(np.squeeze(sim.epsilon(box=td.Box(center=(0, y, z), size=(0, 0, 0)),
                                                     freq=f).values)))
    n_box = eps(0, -0.5)
    assert eps(0, 0.37) > 3.5                     # the core stays the core
    assert eps(1.5, 0.37) == pytest.approx(n_box)  # oxide beside it, up to its top
    assert eps(1.5, 0.9) == pytest.approx(1.0)     # air above


def test_damascene_under_a_ring_and_its_bus():
    """3D (ring-bus gap run): the BOX material fills the core layer beside the bus, in the
    gap and inside the ring; the cores stay; air above them."""
    td = pytest.importorskip("tidy3d")
    import warnings

    import numpy as np
    from tarang.geometries.partial_ring_resonator import get_active_simulation
    from tarang.waveguide.dispersion_mapping.profile import Profile
    sio2, sin = td.Medium(permittivity=1.444 ** 2), td.Medium(permittivity=4.0)
    R, W, H, GAP = 20.0, 0.55, 0.40, 0.30
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = get_active_simulation(radius=R, gap=GAP, wg_width=W, wg_height=H, core_medium=sin,
                                  box_medium=sio2, wavelength_um=0.78,
                                  span_angle_rad=math.radians(30), inner_box_recess_um=0.0,
                                  profile=Profile(trench=True).record())
    f0 = td.C_0 / 0.78

    def at(y, z):
        eps = d.sim.epsilon(box=td.Box(center=(0, 0, z), size=(0, td.inf, 0)),
                            coord_key="centers", freq=f0)
        yy = eps.coords["y"].values
        return float(np.real(np.squeeze(eps.values))[np.argmin(np.abs(yy - y))])
    yb = -(R + W + GAP)
    box = 1.444 ** 2
    assert at(yb, H / 2) == pytest.approx(4.0) and at(-R, H / 2) == pytest.approx(4.0)
    assert at(yb + W / 2 + GAP / 2, H / 2) == pytest.approx(box, abs=1e-3)       # the gap
    assert at(-R + W / 2 + 0.5, H / 2) == pytest.approx(box, abs=1e-3)           # inside the ring
    assert at(yb - 1.0, H / 2) == pytest.approx(box, abs=1e-3)                   # beside the bus
    assert at(-R + 2.0, H + 0.1) == pytest.approx(1.0)                           # air above


def test_damascene_setting_and_key():
    from tarang.design.config import DesignConfig, profile_of
    from tarang.design.stages import settings_key
    a, b = DesignConfig(), DesignConfig()
    b.stack.damascene = True
    assert profile_of(b).trench and profile_of(a).is_default
    assert settings_key(a, "materials") == settings_key(b, "materials")
    assert settings_key(a, "cross_section") != settings_key(b, "cross_section")


# ---- the literature comparison --------------------------------------------------------------- #
def _compare():
    import sys
    sys.path.insert(0, str(ROOT / "validation" / "literature"))
    import compare
    return compare


def test_every_paper_row_is_complete():
    c = _compare()
    rows = c.read_papers()
    assert {r["platform"] for r in rows} >= {"Si3N4", "GaP", "AlGaAs", "Ta2O5"}
    for r in rows:
        assert r["kind"] in c.KINDS, r["id"]
        assert r["stated"] and r["reference_kind"], r["id"]
        for opt in c.options_of(r):
            s = c.setup(r, opt)
            assert s["H"] and s["wl"], r["id"]


def test_options_and_outcomes(monkeypatch):
    c = _compare()
    row = dict(id="x", kind="d2", reference="r", stated="s", not_stated="", options="mode=TE00|TM00",
               fsr_GHz="100", d2_2pi_MHz="1.0", height_um="0.8", width_um="1.0", pump_nm="1550")
    assert [o["mode"] for o in c.options_of(row)] == ["TE00", "TM00"]
    monkeypatch.setitem(c.KINDS, "d2", lambda row, s, steps: dict(ok=s["mode"] == "TM00"))
    x = c.compare_row(row)
    assert x["outcome"] == "consistent with the stated values (mode TM00)"
    row["options"] = ""
    monkeypatch.setitem(c.KINDS, "d2", lambda row, s, steps: dict(ok=True))
    assert c.compare_row(row)["outcome"] == "agrees"
    row["not_stated"] = "the wavelength"
    assert c.compare_row(row)["outcome"] == "consistent with the stated values"
    monkeypatch.setitem(c.KINDS, "d2", lambda row, s, steps: dict(ok=False))
    assert c.compare_row(row)["outcome"] == "disagrees"


def test_fsr_from_the_group_index():
    c = _compare()
    assert c.fsr_GHz(4.0308, 100.0) == pytest.approx(118.4, abs=0.1)     # Chang 2020, TM00


@pytest.mark.slow
def test_broadband_chunks_give_the_same_result():
    from tarang.waveguide.dispersion_mapping import broadband as bb
    mat = dict(core="si3n4", substrate="sio2", box=2.0, cladding=None)
    whole = bb.solve_profile(0.8, 1.6, 1.4, 1.7, 4, 12, None, mat=dict(mat), pump=1.55, chunk=4)
    split = bb.solve_profile(0.8, 1.6, 1.4, 1.7, 4, 12, None, mat=dict(mat), pump=1.55, chunk=1)
    assert whole["neff_TE0"] == pytest.approx(split["neff_TE0"], abs=1e-12)


def test_dispersive_wave_points_option():
    c = _compare()
    assert c.DW_POINTS == 60
    import inspect
    assert "--dw-points" in inspect.getsource(c.main)


def test_core_share_tells_a_core_mode_from_a_slab_mode():
    import numpy as np
    import xarray as xr
    from tarang.waveguide.dispersion_mapping import broadband as bb
    y = np.linspace(-3, 3, 61)
    z = np.linspace(-1, 1.5, 26)
    Y, Z = np.meshgrid(y, z, indexing="ij")
    core = np.exp(-(Y / 0.5) ** 2 - ((Z - 0.3) / 0.2) ** 2)          # in a 1.5 x 0.6 core
    slab = np.exp(-((Z - 0.02) / 0.05) ** 2) * (np.abs(Y) > 2.0)      # a slab mode outside it
    f = np.stack([core, slab], axis=-1)[None, :, :, None, :]          # x, y, z, f, mode
    da = xr.DataArray(f, dims=("x", "y", "z", "f", "mode_index"),
                      coords=dict(x=[0.0], y=y, z=z, f=[1.0], mode_index=[0, 1]))
    zero = da * 0

    class Data:
        Ex, Ey, Ez = zero, da, zero
    assert bb._core_share(Data, 0, 0, 0.6, 1.5) > 0.9
    assert bb._core_share(Data, 1, 0, 0.6, 1.5) < 0.05


def test_d2_reference_kind_with_several_quantities():
    c = _compare()
    assert c.d2_measured("measured")
    assert not c.d2_measured("simulated")
    assert c.d2_measured("D2 measured; n_g simulated")
    assert not c.d2_measured("D2 simulated; n_g measured")
