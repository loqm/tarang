"""The nonlinear coefficient gamma of the pump mode under three models, and their spread.

What an experiment measures is gamma = d beta / d P (or a parametric threshold, which scales as
1 / gamma). A published n2 is then derived from it with a mode area the authors chose:
n2 = gamma_measured A_eff / k0. Such an n2 gives back the measured gamma only with the same
area definition, so TARANG records each n2's convention (tarang/media/materials.json,
``n2_convention``) and computes:

* ``source``: 2 pi n2 / (lambda A_eff), A_eff defined as in the n2's source ('transverse':
  |E_t|^2, Agrawal's definition; 'all-field': |E|^2); for a bulk-measured n2 ('bulk',
  'vectorial') the vectorial value below. The default ([assumptions] gamma_model).
* ``vectorial``: Afshar and Monro, Opt. Express 17, 2298 (2009), Eq. 39, with each
  material's n2 where the field is. Exact for bulk n2 values; with a waveguide-extracted n2
  it counts the high-index enhancement a second time.
* ``core``: 2 pi n2 / (lambda A_eff), A_eff from |E|^2 (TARANG before v0.2.0).

Where the n2's source measured gamma in a waveguide it states (``n2_calibration``), the
vectorial value is also recalibrated to it: n2 is re-derived so that the vectorial overlap of
that waveguide gives the measured gamma, and applied to this design. Both the source
convention and the recalibrated vectorial value reproduce the measured gamma in the source's
own waveguide; they differ only in how gamma carries over to a different waveguide, and
their difference is reported as the model spread.

Exposes: compute(), calibration_n2(), MODELS.
"""
from __future__ import annotations

import math
from typing import Optional

MODELS = ("source", "vectorial", "core")

#: n2 convention -> the area of tarang.waveguide.dispersion_mapping.nonlinear.overlaps
AREA_OF = {"transverse": "transverse", "all-field": "all_field"}


def scalar(n2: float, wl_um: float, aeff_um2: float) -> float:
    """2 pi n2 / (lambda A_eff), 1/(W m)."""
    return 2 * math.pi * n2 / (wl_um * 1e-6 * aeff_um2 * 1e-12)


def vectorial(G: dict, n2: dict) -> float:
    """sum_i n2_i G_i, 1/(W m)."""
    return sum(float(n2.get(r) or 0.0) * g for r, g in G.items())


def calibration_n2(cal_G: dict, n2_others: dict, gamma_measured: float) -> float:
    """The core n2 for which the vectorial overlap of the calibration waveguide gives the
    measured gamma: (gamma_measured - sum_{i != core} n2_i G_i) / G_core."""
    rest = sum(float(n2_others.get(r) or 0.0) * g for r, g in cal_G.items() if r != "core")
    return (float(gamma_measured) - rest) / cal_G["core"]


def compute(ov: dict, n2: dict, wl_um: float, convention: str,
            cal_G: Optional[dict] = None, cal_n2_others: Optional[dict] = None,
            cal_gamma: Optional[float] = None) -> dict:
    """gamma under the three models from one solve's overlaps ``ov`` (G_per_m3, areas_um2),
    the n2 of each role (``n2``: 'core', 'box', 'cladding', ...) and the core n2's area
    convention; with a calibration (overlaps of the source's waveguide, the n2 of its other
    materials and the gamma measured there) also the recalibrated vectorial value."""
    areas = ov.get("areas_um2") or {"all_field": ov["aeff_um2"]}
    n2c = float(n2["core"])
    g_vec = vectorial(ov["G_per_m3"], n2)
    g_core = scalar(n2c, wl_um, areas["all_field"])
    area_key = AREA_OF.get(convention)
    if area_key:
        if area_key not in areas:
            raise ValueError(f"the overlaps hold no {area_key!r} area (solved before v0.3.0?); "
                             "solve them again")
        g_src, a_src = scalar(n2c, wl_um, areas[area_key]), areas[area_key]
    elif convention in ("bulk", "vectorial"):  # a bulk n2: the vectorial overlap is exact
        g_src, a_src = g_vec, None
    else:
        raise ValueError(f"n2 convention {convention!r}: use transverse, all-field, vectorial "
                         "or bulk")
    out = dict(source=g_src, vectorial=g_vec, core=g_core, convention=convention,
               aeff_source_um2=a_src, areas_um2=dict(areas),
               vectorial_recalibrated=None, n2_recalibrated=None)
    if cal_G and cal_gamma:
        n2_cal = calibration_n2(cal_G, cal_n2_others or {}, cal_gamma)
        out["n2_recalibrated"] = n2_cal
        out["vectorial_recalibrated"] = vectorial(ov["G_per_m3"], dict(n2, core=n2_cal))
    ref = out["vectorial_recalibrated"] if out["vectorial_recalibrated"] else g_vec
    out["spread"] = abs(ref - g_src) / g_src if g_src else None
    out["spread_against"] = ("vectorial_recalibrated" if out["vectorial_recalibrated"]
                             else "vectorial")
    return out
