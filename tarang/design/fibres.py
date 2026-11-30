"""Optical fibres whose mode-field diameter (MFD) a coupler design can start from.

Each preset is a fibre's datasheet values: the MFD with its tolerance at the wavelengths the
datasheet gives, and the fibre's operating range. Choosing one in the grating-coupler or
edge-coupler step ([grating] fiber, [edge] fiber) sets the MFD for the design wavelength;
the number stays editable, and a value different from the preset's is reported as "your
value (design.toml)".

The MFD grows roughly in proportion to the wavelength. TARANG does not extrapolate a
datasheet: at a design wavelength the datasheet does not list, it takes the nearest listed
wavelength and says so, so you can replace it with a measured or vendor-supplied value.

Exposes: FIBRES, names_for(), preset(), mfd_for(), label().
"""
from __future__ import annotations

from typing import Optional

#: name -> datasheet values; mfd_um maps a wavelength (um) to (MFD, tolerance) in um
FIBRES = {
    "SMF-28 Ultra": dict(
        maker="Corning", operating_um=(1.26, 1.625),
        mfd_um={1.31: (9.2, 0.4), 1.55: (10.4, 0.5)},
        source="Corning SMF-28 Ultra optical fiber, product information sheet PI-1424-AEN: MFD "
               "9.2 ± 0.4 µm at 1310 nm, 10.4 ± 0.5 µm at 1550 nm"),
    "780HP": dict(
        maker="Coherent (Nufern)", operating_um=(0.78, 0.97),
        mfd_um={0.85: (5.0, 0.5)},
        source="Coherent 780-HP datasheet: MFD 5.0 ± 0.5 µm at 850 nm, operating 780-970 nm"),
    "PM780-HP": dict(
        maker="Coherent (Nufern)", operating_um=(0.77, 1.10),
        mfd_um={0.85: (5.3, 1.0)},
        source="Coherent PM780-HP datasheet: MFD 5.3 ± 1.0 µm at 850 nm, operating 770-1100 nm"),
    "HI 1060": dict(
        maker="Corning", operating_um=(0.98, 1.10),
        mfd_um={0.98: (5.9, 0.3), 1.06: (6.2, 0.3)},
        source="Corning HI 1060 specialty fiber datasheet: MFD 5.9 ± 0.3 µm at 980 nm, "
               "6.2 ± 0.3 µm at 1060 nm"),
    "1060XP": dict(
        maker="Coherent (Nufern)", operating_um=(0.98, 1.60),
        mfd_um={0.98: (5.9, 0.5), 1.06: (6.2, 0.5), 1.55: (9.5, 0.5)},
        source="Coherent 1060-XP datasheet: MFD 5.9 ± 0.5 µm at 980 nm, 6.2 ± 0.5 µm at "
               "1060 nm, 9.5 ± 0.5 µm at 1550 nm, operating 980-1600 nm"),
}

#: the label of "no preset": the MFD typed in is used as it is
OWN = "(your value)"


def preset(name: Optional[str]) -> Optional[dict]:
    """The preset of that name; None for '' or OWN."""
    n = str(name or "").strip()
    if not n or n == OWN:
        return None
    if n not in FIBRES:
        raise ValueError(f"unknown fibre {n!r}; choose one of {', '.join(FIBRES)}, or leave it "
                         "empty and give the MFD yourself")
    return FIBRES[n]


def names_for(wl_um: float) -> list[str]:
    """Presets whose operating range contains the design wavelength, best first (the
    narrowest range, i.e. the fibre made for that band), then the others."""
    inside = [n for n, f in FIBRES.items() if f["operating_um"][0] <= wl_um <= f["operating_um"][1]]
    inside.sort(key=lambda n: FIBRES[n]["operating_um"][1] - FIBRES[n]["operating_um"][0])
    return inside + [n for n in FIBRES if n not in inside]


def mfd_for(name: str, wl_um: float) -> dict:
    """MFD of a preset for the design wavelength: the datasheet value at the nearest listed
    wavelength, its tolerance, that wavelength, whether it is the design wavelength (within
    1 %) and whether the design wavelength is inside the fibre's operating range."""
    f = preset(name)
    if f is None:
        raise ValueError("no preset chosen")
    at = min(f["mfd_um"], key=lambda w: abs(w - wl_um))
    mfd, tol = f["mfd_um"][at]
    lo, hi = f["operating_um"]
    return dict(mfd_um=mfd, tolerance_um=tol, at_um=at, exact=abs(at - wl_um) <= 0.01 * wl_um,
                in_range=lo <= wl_um <= hi, source=f["source"])


def label(name: str, wl_um: float) -> str:
    """One line for a picker: the fibre and the MFD it gives at the design wavelength."""
    m = mfd_for(name, wl_um)
    s = f"{name}: MFD {m['mfd_um']:g} ± {m['tolerance_um']:g} µm at {m['at_um'] * 1e3:.0f} nm"
    if not m["in_range"]:
        s += " (outside its operating range)"
    return s


def note(name: str, wl_um: float) -> str:
    """What to know about a preset at the design wavelength ('' when nothing)."""
    m = mfd_for(name, wl_um)
    parts = []
    if not m["in_range"]:
        lo, hi = FIBRES[name]["operating_um"]
        parts.append(f"{wl_um * 1e3:.0f} nm is outside the {name}'s operating range "
                     f"({lo * 1e3:.0f}-{hi * 1e3:.0f} nm): it may not be single-mode or may be "
                     "lossy there")
    if not m["exact"]:
        parts.append(f"the datasheet gives the MFD at {m['at_um'] * 1e3:.0f} nm, not at "
                     f"{wl_um * 1e3:.0f} nm; the MFD scales roughly with the wavelength, so "
                     "replace it with a measured or vendor value if the difference matters")
    return "; ".join(parts)
