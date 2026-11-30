"""Material properties beyond n and k, each with its source.

``media.json`` maps a material key to its index table; ``materials.json`` (this module's
registry) adds what a comb design needs besides the index: the Kerr index n2, the
thermo-optic coefficient dn/dT, the band gap and the measured transparency window.
A value that is not recorded is ``None``: TARANG then uses your value from the design
settings, and asks for one where the design needs it, instead of falling back silently
to another material's number.

Each n2 also records the mode-area convention its source extracted it with
(``n2_convention``) and, where the source measured the nonlinear coefficient gamma in a
waveguide it states, that waveguide (``n2_calibration``): an n2 obtained as
gamma_measured x A_eff / k0 is only consistent with the same A_eff definition
(tarang.design.lle, gamma models).

A material given as your own CSV file has no entry here; its properties come from your
settings only.

Exposes: info(), known(), two_photon_edge_um(), table_index(), H_EV_UM, N2_CONVENTIONS.
A crystal (LiNbO3, AlN, 4H-SiC, sapphire) has two index tables; see tarang.media.crystal.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Optional

REGISTRY_FILE = Path(__file__).with_name("materials.json")

#: h c / e in eV µm: a photon of wavelength λ (µm) has energy H_EV_UM / λ (eV)
H_EV_UM = 1.239842

_FIELDS = ("name", "n2_m2_w", "n2_source", "dn_dT_per_K", "dn_dT_source", "band_gap_ev",
           "band_gap_source", "transparent_um", "transparent_source", "family",
           "n2_convention", "n2_convention_basis", "n2_calibration")

#: mode-area conventions an n2 can have been extracted with (materials.json n2_convention)
N2_CONVENTIONS = ("transverse", "all-field", "vectorial", "bulk")


@dataclass(frozen=True)
class MaterialInfo:
    key: str
    name: str
    n2_m2_w: Optional[float]
    n2_source: str
    dn_dT_per_K: Optional[float]
    dn_dT_source: str
    band_gap_ev: Optional[float]
    band_gap_source: str
    transparent_um: Optional[tuple]
    transparent_source: str
    family: str
    n2_convention: str = ""
    n2_convention_basis: str = ""
    n2_calibration: Optional[dict] = None
    anisotropy: str = ""          # "uniaxial" for a crystal (two index tables, o and e)


@lru_cache(maxsize=1)
def _registry() -> dict:
    data = json.loads(REGISTRY_FILE.read_text(encoding="utf-8"))
    data.pop("_about", None)
    for key, entry in data.items():
        missing = [f for f in _FIELDS if f not in entry]
        if missing:
            raise ValueError(f"{REGISTRY_FILE.name}: entry {key!r} lacks {missing}")
        conv = entry["n2_convention"]
        if conv and conv not in N2_CONVENTIONS:
            raise ValueError(f"{REGISTRY_FILE.name}: entry {key!r}: n2_convention {conv!r} is "
                             f"not one of {', '.join(N2_CONVENTIONS)}")
    return data


def known() -> list[str]:
    """Keys with an entry in the registry."""
    return sorted(_registry())


def info(key) -> Optional[MaterialInfo]:
    """The registry entry of a material key ('air' included); None for a CSV path or a key
    without an entry."""
    k = str(key or "").strip().lower().split("@", 1)[0]       # a crystal's orientation aside
    if k in {"none", ""} or k.endswith(".csv"):
        return None
    e = _registry().get(k)
    if e is None:
        return None
    tr = e["transparent_um"]
    return MaterialInfo(key=k, name=e["name"], n2_m2_w=e["n2_m2_w"], n2_source=e["n2_source"],
                        dn_dT_per_K=e["dn_dT_per_K"], dn_dT_source=e["dn_dT_source"],
                        band_gap_ev=e["band_gap_ev"], band_gap_source=e["band_gap_source"],
                        transparent_um=tuple(tr) if tr else None,
                        transparent_source=e["transparent_source"], family=e["family"],
                        n2_convention=e["n2_convention"],
                        n2_convention_basis=e["n2_convention_basis"],
                        n2_calibration=e["n2_calibration"],
                        anisotropy=e.get("anisotropy", ""))


def two_photon_edge_um(band_gap_ev: float) -> float:
    """Longest wavelength at which two photons together bridge the band gap
    (2 h c / λ >= E_g): two-photon absorption is possible below it."""
    return 2 * H_EV_UM / float(band_gap_ev)


def table_index(key, wl_um: float, axis: Optional[str] = None) -> Optional[float]:
    """Real index of a material at wl_um straight from its table (linear interpolation, no
    fit): for quick estimates such as default ranges. None for air-like or unreadable keys.
    A crystal has two tables: ``axis`` 'o' (the default) or 'e'."""
    import numpy as np
    k = str(key or "").strip()
    if k.lower() in {"air", "none", ""}:
        return 1.0
    try:
        from tarang.media.medium_helper import _material_path
        data = np.genfromtxt(_material_path(k, axis), delimiter=",", names=True)
        wl = np.asarray(data[data.dtype.names[0]], dtype=float)
        n = np.asarray(data["n"], dtype=float)
        order = np.argsort(wl)
        return float(np.interp(float(wl_um), wl[order], n[order]))
    except Exception:                                    # noqa: BLE001
        return None


def n2_of_core(core, given: Optional[float] = None, what: str = "--n2") -> float:
    """The Kerr index a command-line tool uses: ``given`` if set, else the published value of
    the core material its records were solved with; SystemExit naming ``what`` otherwise
    (never another material's value)."""
    if given is not None:
        return float(given)
    inf = info(core)
    if inf is not None and inf.n2_m2_w:
        return float(inf.n2_m2_w)
    raise SystemExit(f"No Kerr index recorded for core {core!r}: give {what} (m^2/W).")
