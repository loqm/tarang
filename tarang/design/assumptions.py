"""Values the design assumes rather than computes, with where each comes from.

The loss presets are starting points taken from publications; your own measured values
replace them (``ring.scattering_loss_db_cm`` / ``ring.absorption_loss_db_cm``). The
table returned by :func:`table` is shown at the start of a run, written to the report
and to ``benchmark_pack/assumptions.csv``.
"""
from __future__ import annotations

from typing import Optional

#: name -> scattering and absorption loss (dB/cm), source and note.
LOSS_PRESETS: dict[str, dict] = {
    "typical_ebl": dict(
        scattering_db_cm=0.3, absorption_db_cm=0.1,
        short="Colación et al., Sci. Rep. (2025)",
        source="Colación, Rukh, Buck, Drake, Sci. Rep. (2025), doi:10.1038/s41598-025-30946-x",
        note="EBL-patterned, annealed LPCVD Si3N4 microrings (620 nm film) with intrinsic Q "
             "about 0.9-1.1 x 10^6, i.e. about 0.4 dB/cm at n_g = 2.2. The split between "
             "scattering and absorption is an assumption."),
    "annealed_low_loss": dict(
        scattering_db_cm=0.020, absorption_db_cm=0.001,
        short="Xuan et al., Optica 3, 1171 (2016)",
        source="Xuan et al., Optica 3, 1171 (2016), doi:10.1364/OPTICA.3.001171",
        note="600 nm LPCVD Si3N4, annealed at 1150-1200 °C, oxide-clad: intrinsic Q 1.7 x 10^7, "
             "loss about 2.1 dB/m in total (scattering and absorption). Split assumed."),
    "state_of_the_art": dict(
        scattering_db_cm=0.0067, absorption_db_cm=0.0013,
        short="Ji et al., Optica 4, 619 (2017)",
        source="Ji et al., Optica 4, 619 (2017), doi:10.1364/OPTICA.4.000619",
        note="730 nm Si3N4, oxide-clad: 0.8 dB/m total (upper bound), bulk absorption "
             "0.13 dB/m measured; intrinsic Q 3.7 x 10^7."),
}

MFD_SOURCE = "Corning SMF-28 single-mode fibre: MFD 10.4 ± 0.5 µm at 1550 nm (datasheet)"
#: the MFD every design starts with ([grating] mfd_um): SMF-28's at 1550 nm
DEFAULT_MFD_UM = 10.4
OWN_VALUE = "your value (design.toml)"


def mfd_source(cfg, which: str = "grating") -> tuple[str, str]:
    """(source, note) of the fibre MFD of the grating ('grating') or the edge coupler ('edge'):
    the chosen fibre's datasheet when the MFD is its value, SMF-28 for the untouched default
    of a grating, otherwise your value."""
    from tarang.design import fibres
    wl = float(cfg.run.wavelength_um)
    sec = getattr(cfg, which)
    mfd = float(sec.mfd_um if which == "grating" else sec.fiber_mfd_um)
    name = str(getattr(sec, "fiber", "") or "")
    if name and name != fibres.OWN:
        m = fibres.mfd_for(name, wl)
        if abs(mfd - m["mfd_um"]) < 1e-9:
            return m["source"], fibres.note(name, wl)
        return OWN_VALUE, (f"differs from the {name} datasheet value ({m['mfd_um']:g} µm at "
                           f"{m['at_um'] * 1e3:.0f} nm)")
    if which == "grating" and abs(mfd - DEFAULT_MFD_UM) < 1e-9:
        off = abs(wl - 1.55) > 0.05
        return MFD_SOURCE, ("the default; at " f"{wl * 1e3:.0f} nm choose your fibre "
                            "([grating] fiber) or give its MFD" if off else "")
    return OWN_VALUE, ""


# ---- material properties: your value, else the material registry --------------------- #
#: name -> (setting in [assumptions], role in [materials], registry field, what it is)
MATERIAL_VALUES = {
    "n2": ("n2_m2_w", "core", "n2_m2_w", "Kerr index n2 of the core", "m^2/W"),
    "dn_dT_core": ("dn_dT_core_per_K", "core", "dn_dT_per_K",
                   "thermo-optic coefficient of the core", "1/K"),
    "dn_dT_box": ("dn_dT_box_per_K", "box", "dn_dT_per_K",
                  "thermo-optic coefficient of the BOX", "1/K"),
}



#: absorption note per material family (materials.json "family"); "" for a CSV or unknown key
ABSORPTION_NOTES = {
    "si3n4": "Unannealed LPCVD/PECVD nitride absorbs near 1520 nm (N-H bonds); use a larger "
             "value for unannealed films.",
    "ta2o5": "Sputtered tantala is usually annealed in oxygen to lower its absorption; use the "
             "value measured on your film.",
    "iii-v": "Below the band gap the loss comes mostly from the etched surfaces; two-photon "
             "absorption is checked in the materials stage. Use the value measured on your film.",
    "si": "Silicon adds two-photon and free-carrier absorption at high power below about "
          "2.2 um; the loss here is the linear part only.",
}


def absorption_note(core) -> str:
    """The absorption note for the core's material family (a generic one otherwise)."""
    from tarang.media.materials import info
    inf = info(core)
    return ABSORPTION_NOTES.get(inf.family if inf else "",
                                "Use the absorption measured on your film.")

GAMMA_MODEL_SOURCES = {
    "source": "2 pi n2 / (lambda A_eff), A_eff defined as in the paper the n2 comes from",
    "vectorial": "Afshar and Monro, Opt. Express 17, 2298 (2009), Eq. 39, each material's n2",
    "core": "2 pi n2 / (lambda A_eff), A_eff from |E|^2 (as before v0.2.0)",
}


def n2_convention(cfg) -> tuple[str, str]:
    """(convention, basis) of the core's n2: your [assumptions] n2_convention, else the
    registry's for the core material (when the n2 is the registry's), else 'transverse'."""
    from tarang.media import materials
    mine = str(getattr(cfg.assumptions, "n2_convention", "") or "")
    if mine:
        return mine, OWN_VALUE
    inf = materials.info(cfg.materials.core)
    value, src = material_value(cfg, "n2")
    if inf is not None and inf.n2_convention and src != OWN_VALUE:
        return inf.n2_convention, inf.n2_convention_basis
    return "transverse", ("assumed: Agrawal's definition, the usual one for a waveguide-measured "
                          "n2 (set [assumptions] n2_convention if yours differs)")


def n2_convention_row(cfg) -> dict:
    conv, basis = n2_convention(cfg)
    return dict(quantity="n2 area convention", value=conv, unit="", source=basis or "-",
                note="gamma = 2 pi n2 / (lambda A_eff) with this A_eff gives back the gamma "
                     "measured where the n2 was extracted")


def material_value(cfg, name: str) -> tuple[Optional[float], str]:
    """(value, source) of a material property ('n2', 'dn_dT_core', 'dn_dT_box'): your
    setting if given, otherwise the published value recorded for the material in
    tarang/media/materials.json; (None, why) if neither exists."""
    from tarang.media import materials
    setting, role, field_, _, _ = MATERIAL_VALUES[name]
    key = getattr(cfg.materials, role)
    inf = materials.info(key)
    reg = getattr(inf, field_) if inf else None
    reg_src = getattr(inf, field_.replace("_m2_w", "").replace("_per_K", "") + "_source", "") \
        if inf else ""
    mine = getattr(cfg.assumptions, setting)
    if mine is not None:
        if reg is not None and _same(mine, reg):
            return float(mine), reg_src
        return float(mine), "your value (design.toml)"
    if reg is not None:
        return float(reg), reg_src
    return None, (f"not recorded for {key!r} (tarang/media/materials.json); set "
                  f"[assumptions] {setting}")


def _same(a, b) -> bool:
    a, b = float(a), float(b)
    return a == b or abs(a - b) <= 1e-9 * max(abs(a), abs(b))


def required(cfg, name: str) -> float:
    """The value of a material property the design cannot do without; a SettingsError that
    says which setting to fill when it is neither set nor recorded."""
    value, why = material_value(cfg, name)
    if value is None:
        from tarang.design.config import SettingsError
        setting, role, _, what, unit = MATERIAL_VALUES[name]
        key = getattr(cfg.materials, role)
        raise SettingsError(f"The {what} is not recorded for {key!r} in "
                            f"tarang/media/materials.json and not set. Give it in the design "
                            f"settings: [assumptions] {setting} = <value in {unit}>.")
    return value


def n2(cfg) -> float:
    """Kerr index n2 of the core, m^2/W."""
    return required(cfg, "n2")


def preset(name: str) -> dict:
    try:
        return LOSS_PRESETS[str(name).strip().lower()]
    except KeyError:
        raise ValueError(f"unknown loss preset {name!r}; choose one of "
                         f"{', '.join(LOSS_PRESETS)}") from None



def _profile_rows(cfg) -> list:
    """The cross-section profile, when it is not a plain strip (tables of plain-strip
    designs unchanged)."""
    from tarang.design.config import profile_of
    p = profile_of(cfg)
    if p.is_default:
        return []
    return [dict(quantity="cross-section profile", value=p.label(), unit="",
                 source="your process",
                 note="in every local mode solve (maps, check, ring dispersion, LLE inputs) "
                      "and in the 3D cloud runs (ring-bus gap, taper, edge facet, focusing "
                      "grating); the 2D grating runs are uniform across the width, so it does "
                      "not enter them")]


def _material_row(cfg, name: str, note: str) -> dict:
    value, source = material_value(cfg, name)
    _, _, _, what, unit = MATERIAL_VALUES[name]
    return dict(quantity=what, value=value if value is not None else "not set", unit=unit,
                source=source, note=note)


def loss_source(cfg, which: str) -> str:
    """'preset <name>: <source>' if the value equals the preset's, else 'your value'."""
    p = preset(cfg.ring.loss_preset)
    value = getattr(cfg.ring, f"{which}_loss_db_cm")
    if value is None or abs(float(value) - p[f"{which}_db_cm"]) < 1e-12:
        return f"preset '{cfg.ring.loss_preset}': {p['source']}"
    return "your value (design.toml)"


def table(cfg, results: Optional[dict] = None) -> list[dict]:
    """Every assumed value: quantity, value, unit, source, note."""
    results = results or {}
    g, s, x, r = cfg.grating, cfg.stack, cfg.cross_section, cfg.ring
    p = preset(r.loss_preset)
    scat = r.scattering_loss_db_cm if r.scattering_loss_db_cm is not None else p["scattering_db_cm"]
    absl = r.absorption_loss_db_cm if r.absorption_loss_db_cm is not None else p["absorption_db_cm"]
    rows = [
        dict(quantity="scattering loss", value=scat, unit="dB/cm",
             source=loss_source(cfg, "scattering"), note=p["note"]),
        dict(quantity="absorption loss", value=absl, unit="dB/cm",
             source=loss_source(cfg, "absorption"),
             note=absorption_note(cfg.materials.core)),
        _material_row(cfg, "n2", "Threshold, gamma and the LLE inputs (threshold ±~2x)."),
        dict(quantity="nonlinear coefficient model",
             value=str(getattr(cfg.assumptions, "gamma_model", "source")), unit="",
             source=GAMMA_MODEL_SOURCES.get(str(getattr(cfg.assumptions, "gamma_model", "source")),
                                            ""),
             note="all three models (source convention, vectorial, core-only) are written to "
                  "lle/lle_inputs.json; their spread is the model uncertainty of gamma"),
        n2_convention_row(cfg),
        _material_row(cfg, "dn_dT_core", "For the resonance shift with temperature only."),
        _material_row(cfg, "dn_dT_box", "PECVD SiOx; thermal oxide is close."
                      if str(cfg.materials.box).lower().startswith("sio2")
                      else "For the resonance shift with temperature only."),
        dict(quantity="fibre mode-field diameter", value=g.mfd_um, unit="um",
             source=mfd_source(cfg, "grating")[0],
             note="; ".join(x for x in ("Gaussian beam with its waist at the source plane.",
                                        mfd_source(cfg, "grating")[1]) if x)),
        dict(quantity="fibre angle from vertical", value=g.fiber_angle_deg, unit="deg",
             source="your setup", note=f"beam travels {g.fiber_tilt} the waveguide"),
        dict(quantity="width tolerance", value=x.tolerance_width_um, unit="um",
             source="your process", note="± around the chosen width"),
        dict(quantity="thickness tolerance", value=x.tolerance_height_um, unit="um",
             source="your process", note="± around the chosen film thickness"),
        dict(quantity="sidewalls", value="vertical", unit="",
             source="model limit", note="every design simulation uses 90° sidewalls; "
                                         "checks.sidewall_sweep_deg shows the effect of "
                                         "sloped walls"),
        dict(quantity="BOX thickness", value=s.box_height_um, unit="um", source="your wafer",
             note="Si handle below the BOX in the grating simulation"),
        *_profile_rows(cfg),
        dict(quantity="smallest lithography feature", value=g.min_feature_um, unit="um",
             source="your process", note="grating teeth and grooves narrower than this are "
                                         "not simulated"),
    ]
    if str(getattr(cfg.run, "coupling", "grating") or "grating").lower() == "edge":
        e = cfg.edge
        drop = {"fibre mode-field diameter", "fibre angle from vertical", "smallest lithography feature"}
        rows = [r_ for r_ in rows if r_["quantity"] not in drop]
        src, extra = mfd_source(cfg, "edge")
        if src == OWN_VALUE:
            src = "your fibre's datasheet (design.toml)"
        rows.insert(3, dict(quantity="lensed-fibre spot (MFD)", value=e.fiber_mfd_um, unit="um",
                            source=src,
                            note=f"± {e.mfd_tolerance_um:g} µm; round Gaussian spot, waist at the "
                                 "working distance, TE" + (f"; {extra}" if extra else "")))
        rows.insert(4, dict(quantity="chip facet", value="flat", unit="", source="model limit",
                            note="cleaved or polished, perpendicular to the waveguide, no coating"))
        for r_ in rows:
            if r_["quantity"] == "BOX thickness":
                r_["note"] = "Si handle below the BOX in the facet mode solve"
    return with_measured(cfg, rows)


#: setting -> the row of the table that shows it
KEY_ROWS = {"ring.scattering_loss_db_cm": "scattering loss", "ring.absorption_loss_db_cm": "absorption loss",
            "assumptions.n2_m2_w": "Kerr index n2 of the core",
            "assumptions.dn_dT_core_per_K": "thermo-optic coefficient of the core",
            "assumptions.dn_dT_box_per_K": "thermo-optic coefficient of the BOX",
            "grating.mfd_um": "fibre mode-field diameter", "grating.fiber_angle_deg": "fibre angle from vertical",
            "cross_section.tolerance_width_um": "width tolerance",
            "cross_section.tolerance_height_um": "thickness tolerance",
            "stack.box_height_um": "BOX thickness", "grating.min_feature_um": "smallest lithography feature",
            "edge.fiber_mfd_um": "lensed-fibre spot (MFD)"}
#: settings with no row of their own: the row added when they hold a measured value
EXTRA_ROWS = {"stack.core_height_um": ("film thickness", "um"),
              "cross_section.height_um": ("film thickness", "um"),
              "cross_section.width_um": ("core width", "um")}


def measured_source(cfg) -> str:
    s = str(cfg.measured.source).strip()
    return f"measured: {s}" if s else "measured (your value)"


def with_measured(cfg, rows: list[dict]) -> list[dict]:
    """The table with your measured values in it: their rows say "measured: <source>",
    a measured Q_i or cutback loss replaces the assumed scattering loss, and a measured
    coupler loss is added."""
    m, src = cfg.measured, measured_source(cfg)
    by = {r_["quantity"]: r_ for r_ in rows}
    for k in m.keys:
        sec, _, key = str(k).partition(".")
        value = getattr(getattr(cfg, sec, None), key, None)
        if k in KEY_ROWS and KEY_ROWS[k] in by:
            by[KEY_ROWS[k]]["source"] = src
        elif value is not None:
            q, unit = EXTRA_ROWS.get(k, (k, ""))
            if q not in by:
                by[q] = dict(quantity=q, value=value, unit=unit, source=src, note="")
                rows.insert(0, by[q])
    if m.q_intrinsic is not None or m.propagation_loss_db_cm is not None:
        rows = [r_ for r_ in rows if r_["quantity"] != "scattering loss"]
        if m.q_intrinsic is not None:
            row = dict(quantity="intrinsic Q of the ring", value=m.q_intrinsic, unit="", source=src,
                       note="Gives the loss: α = 2π n_g / (λ Q_i); the straight part is α minus the "
                            "bend loss. Replaces the assumed scattering loss.")
        else:
            row = dict(quantity="propagation loss (cutback)", value=m.propagation_loss_db_cm,
                       unit="dB/cm", source=src, note="Replaces the assumed scattering loss.")
        rows.insert(0, row)
        for r_ in rows:
            if r_["quantity"] == "absorption loss":
                r_["note"] = ("Kept; the rest of the measured loss counts as scattering. "
                              + r_["note"])
    if m.coupler_loss_db is not None:
        rows.append(dict(quantity="coupler insertion loss", value=m.coupler_loss_db, unit="dB",
                         source=src, note="Per coupler; shown next to the simulated one, the "
                                          "simulation itself is unchanged."))
    return rows
