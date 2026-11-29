"""v0.1.0 API names, and the pre-v0.1.0 names removed in v0.2.0. Local only.

Since v0.1.0 the old names worked with a DeprecationWarning; since v0.2.0 using one stops
with an error that names its replacement.

    python -m pytest tests/test_api_compat.py -q

New names                       Old names (an error naming the new one since v0.2.0)
------------------------------  ------------------------------------------------
packages grating_coupler,       gratingCoupler, edgeCoupler, ringResonator
  edge_coupler, ring_resonator
classes EdgeCoupler,            edgeCoupler, halfringResonator, ringResonator,
  HalfRingResonator, ...          partialRingResonator, resonatorArc
box_medium / box_height         sub_medium, substrate_medium / substrate_height
  (oxide under the core)          (waveguide, edge coupler, rings, arc)
handle_medium / handle_height   substrate_medium / substrate_height
  (Si wafer, grating coupler)     (grating coupler only)
top_cladding_medium / _height   cladding_medium / cladding_height
wavelength_um                   wavelength0, wavelength0_um
fine/coarse_steps_per_wvl       fine/coarse_min_steps_per_wvl (waveguide)
"""
import ast
import importlib
import inspect
import pathlib

import numpy as np
import pytest
import tidy3d as td

import tarang.utilities.cloud_run as cr

REPO = pathlib.Path(__file__).resolve().parents[1]

# The short partial ring used here ends inside the domain on purpose; TARANG warns about that.
pytestmark = pytest.mark.filterwarnings("ignore:The supplied partial-ring geometry")


def _m(n):
    return td.Medium(permittivity=n ** 2)


SIN, SIO2, SI, AIR = _m(1.996), _m(1.444), _m(3.476), _m(1.0)
fp = cr.sim_fingerprint


# ---- packages and classes -------------------------------------------------- #
@pytest.mark.parametrize("module,old,new", [
    ("tarang.edge_coupler", "edgeCoupler", "EdgeCoupler"),
    ("tarang.ring_resonator", "ringResonator", "RingResonator"),
    ("tarang.ring_resonator", "halfringResonator", "HalfRingResonator"),
    ("tarang.ring_resonator", "partialRingResonator", "PartialRingResonator"),
    ("tarang.ring_resonator", "resonatorArc", "ResonatorArc"),
    ("tarang.ring_resonator.ring_resonator", "partialRingResonator", "PartialRingResonator"),
])
def test_old_class_names_name_the_new_class(module, old, new):
    mod = importlib.import_module(module)
    with pytest.raises(ImportError, match=f"{new}.*removed in v0.2.0"):
        getattr(mod, old)
    with pytest.raises(ImportError, match=new):                 # `from pkg import oldName`
        exec(f"from {module} import {old}", {})
    assert inspect.isclass(getattr(mod, new))
    with pytest.raises(AttributeError):                         # other names: the usual error
        getattr(mod, "noSuchName")


def test_ring_cache_labels_keep_pre_rename_names():
    """Cache folders and cloud task names embed these; renaming the classes must not change them."""
    from tarang.ring_resonator import HalfRingResonator, PartialRingResonator, RingResonator
    assert (HalfRingResonator._cache_label, RingResonator._cache_label,
            PartialRingResonator._cache_label) == ("halfringResonator", "ringResonator",
                                                   "partialRingResonator")


# ---- keyword arguments: an old name is an error naming the new one ---------- #
def _edge(**kw):
    import tarang.geometries.edge_coupler as g
    base = dict(tip_width=0.2, taper_length=10.0, wg_width=0.8, wg_height=0.8, core_medium=SIN,
                top_cladding_medium=AIR, fine_steps_per_wvl=8, coarse_steps_per_wvl=6, out_coupling=True)
    return g.get_active_simulation(**base, **kw)


def _ring(**kw):
    import tarang.geometries.partial_ring_resonator as g
    base = dict(radius=20.0, gap=0.3, wg_width=0.8, wg_height=0.8, core_medium=SIN,
                span_angle_rad=np.pi / 6, fine_steps_per_wvl=8, coarse_steps_per_wvl=6)
    return g.get_active_simulation(**base, **kw)


def _arc(**kw):
    import tarang.geometries.resonator_arc as g
    base = dict(radius=20.0, wg_width=0.8, wg_height=0.8, core_medium=SIN, bend_angle_deg=30.0,
                fine_steps_per_wvl=8, coarse_steps_per_wvl=6)
    return g.get_active_simulation(**base, **kw)


def _wg(**kw):
    import tarang.geometries.ridge_waveguide as g
    return g.get_passive_simulation(width=0.8, height=0.7, length=2.0, core_medium=SIN,
                                    wavelength_um=1.55, **kw)


def _gc_cfg(**kw):
    from tarang.grating_coupler.grating_coupler import GratingConfig
    base = dict(wavelength_um=1.55, theta_deg=-12.0, mfd=10.4, source_x=3.84, source_gap=2.0,
                core_height=0.8, box_height=4.0, etch_depth=0.5, period=0.82, ff=0.51, n_teeth=22,
                w_grating=10.4, pol_angle=np.pi / 2, buffer=3.0)
    return GratingConfig(**base, **kw)


def _gc(cfg, **kw):
    from tarang.grating_coupler.grating_coupler import GratingCoupler
    return GratingCoupler.from_config(cfg, core_medium=SIN, box_medium=SIO2,
                                      fine_steps_per_wvl=8, coarse_steps_per_wvl=6, **kw)


CASES = {
    "edge": (_edge, dict(box_medium=SIO2, box_height=3.0, wavelength_um=1.55),
             dict(substrate_medium=SIO2, substrate_height=3.0, wavelength0=1.55)),
    "ring": (_ring, dict(box_medium=SIO2, box_height=3.0, wavelength_um=1.55),
             dict(substrate_medium=SIO2, substrate_height=3.0, wavelength0=1.55)),
    "arc": (_arc, dict(box_medium=SIO2, top_cladding_medium=SIO2, wavelength_um=1.55),
            dict(substrate_medium=SIO2, cladding_medium=SIO2, wavelength0=1.55)),
    "waveguide": (_wg, dict(box_medium=SIO2, box_height=3.0, fine_steps_per_wvl=12, coarse_steps_per_wvl=8),
                  dict(sub_medium=SIO2, substrate_height=3.0, fine_min_steps_per_wvl=12,
                       coarse_min_steps_per_wvl=8)),
}


@pytest.mark.parametrize("name", list(CASES))
def test_old_keywords_are_errors_naming_the_new_ones(name):
    build, new_kw, old_kw = CASES[name]
    build(**new_kw)                                       # the new names build it
    for o, n in zip(old_kw, new_kw):
        kw = dict(new_kw)
        kw.pop(n)
        kw[o] = old_kw[o]
        with pytest.raises(TypeError, match=f"'{o}' was renamed '{n}'.*removed in v0.2.0"):
            build(**kw)


def test_grating_substrate_medium_names_the_si_handle():
    """The safety-critical case: in the grating coupler the old `substrate_medium` was the
    Si handle, not the oxide. Its error must point to handle_medium, never box_medium."""
    with pytest.raises(TypeError, match="'handle_height'"):
        _gc_cfg(substrate_height=8.0)
    with pytest.raises(TypeError, match="'top_cladding_height'"):
        _gc_cfg(cladding_height=2.0)
    cfg = _gc_cfg(top_cladding_height=2.0, handle_height=8.0)
    with pytest.raises(TypeError, match="'handle_medium'") as err:
        _gc(cfg, substrate_medium=SI, top_cladding_medium=AIR)
    assert "box_medium" not in str(err.value)
    with pytest.raises(TypeError, match="'top_cladding_medium'"):
        _gc(cfg, handle_medium=SI, cladding_medium=AIR)
    new = _gc(cfg, handle_medium=SI, top_cladding_medium=AIR)
    no_handle = _gc(cfg, top_cladding_medium=AIR)
    assert fp(no_handle.sim) != fp(new.sim)           # the handle really is in the simulation


def test_port_buffer_um_says_what_replaced_it():
    with pytest.raises(TypeError, match="input_monitor_distance_um.*source_boundary_offset_um"):
        _arc(box_medium=SIO2, wavelength_um=1.55, port_buffer_um=2.0)


# ---- attributes ------------------------------------------------------------ #
def test_old_attribute_names_are_errors_naming_the_new_ones():
    edge = _edge(box_medium=SIO2, wavelength_um=1.55)
    assert edge.wavelength_um == 1.55
    with pytest.raises(AttributeError, match="'wavelength0' was renamed 'wavelength_um'"):
        edge.wavelength0
    wg = _wg(box_medium=SIO2)
    with pytest.raises(AttributeError, match="'box_medium'"):
        wg.sub_medium
    cfg = _gc_cfg(top_cladding_height=2.0, handle_height=8.0)
    with pytest.raises(AttributeError, match="'handle_height'"):
        cfg.substrate_height = 6.0
    assert cfg.handle_height == 8.0
    with pytest.raises(AttributeError, match="no attribute 'no_such_attribute'"):
        edge.no_such_attribute


# ---- nested-sampler dictionaries ------------------------------------------- #
@pytest.mark.parametrize("where,old,new", [
    ("fixed", "wavelength0_um", "wavelength_um"), ("fixed", "cladding_height", "top_cladding_height"),
    ("fixed", "substrate_height", "handle_height"), ("materials", "sub_medium", "handle_medium"),
    ("materials", "cladding_medium", "top_cladding_medium")])
def test_nested_sampler_old_dictionary_keys_are_errors(tmp_path, where, old, new):
    from tarang.grating_coupler.nested_sampler import GratingCouplerBayesianOptimizer as Opt
    fixed = dict(wavelength_um=1.55, theta_deg=-12.0, mfd=10.4, source_gap=2.0, core_height=0.8,
                 top_cladding_height=2.0, box_height=4.0, handle_height=8.0, w_grating=10.4,
                 buffer=3.0)
    mats = dict(core_medium=SIN, box_medium=SIO2, handle_medium=None, top_cladding_medium=AIR)
    opt = Opt(fixed_params=fixed, materials=mats, output_dir=tmp_path / "new",
              show_corner_plots=False)
    assert opt.fixed_params["wavelength_um"] == 1.55
    d = fixed if where == "fixed" else mats
    bad = {k: v for k, v in d.items() if k != new}
    bad[old] = d[new]
    kw = dict(fixed_params=bad, materials=mats) if where == "fixed" else dict(
        fixed_params=fixed, materials=bad)
    with pytest.raises(ValueError, match=f"'{old}' was renamed '{new}'"):
        Opt(**kw, output_dir=tmp_path / "old", show_corner_plots=False)


# ---- no old names left in the public API ------------------------------------ #
OLD = {"sub_medium", "substrate_medium", "cladding_medium", "substrate_height", "cladding_height",
       "wavelength0", "wavelength0_um", "fine_min_steps_per_wvl", "coarse_min_steps_per_wvl"}
PACKAGES = ("geometries", "edge_coupler", "grating_coupler", "ring_resonator", "waveguide")


def test_no_public_signature_uses_old_names():
    offenders, scanned = [], 0
    for pkg in PACKAGES:
        for path in (REPO / "tarang" / pkg).glob("*.py"):   # dispersion_mapping has its own API
            scanned += 1
            tree = ast.parse(path.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.FunctionDef) and (not node.name.startswith("_") or node.name == "__init__"):
                    bad = [a.arg for a in node.args.args + node.args.kwonlyargs if a.arg in OLD]
                    if bad:
                        offenders.append(f"{path.relative_to(REPO)}:{node.name} {bad}")
    assert scanned >= 15, "no source files found: check the package path"
    assert not offenders, offenders


def test_every_alias_points_at_a_real_parameter():
    """Guards against typos in @renamed_params mappings."""
    for name in ("geometries.edge_coupler", "geometries.full_ring_resonator",
                 "geometries.grating_coupler", "geometries.half_ring_resonator",
                 "geometries.partial_ring_resonator", "geometries.resonator_arc",
                 "geometries.ridge_waveguide", "edge_coupler.edge_coupler",
                 "edge_coupler.optimization_sweep", "grating_coupler.grating_coupler",
                 "ring_resonator.ring_resonator", "ring_resonator.resonator_arc",
                 "ring_resonator.ring_gap_sweep", "ring_resonator.ring_radius_sweep",
                 "waveguide.waveguide", "waveguide.mode_sweep", "waveguide.dispersion_sweep",
                 "waveguide.confinement_sweep"):
        importlib.import_module("tarang." + name)
    import sys
    checked = 0
    for name, mod in list(sys.modules.items()):
        parts = name.split(".")
        if parts[0] != "tarang" or len(parts) < 2 or parts[1] not in PACKAGES or mod is None:
            continue
        for obj in list(vars(mod).values()):
            funcs = [obj] if callable(obj) else []
            if inspect.isclass(obj) and obj.__module__ == name:
                funcs = [v for v in vars(obj).values() if callable(v) or isinstance(v, classmethod)]
            for f in funcs:
                f = getattr(f, "__func__", f)
                mapping = getattr(f, "__renamed_params__", None)
                if mapping:
                    params = inspect.signature(f).parameters
                    for old, new in mapping.items():
                        assert new in params and old not in params, (f.__qualname__, old, new)
                        checked += 1
    assert checked >= 60
