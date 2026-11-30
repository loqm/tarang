"""Uniaxial crystals (LiNbO3, AlN, 4H-SiC, sapphire) with their optic axis along a chip axis.

A uniaxial crystal has an ordinary index n_o for light polarised perpendicular to its optic
axis (the crystal's c, or z, axis) and an extraordinary index n_e for light polarised along it.
In the crystal's own axes (x, y, z) its relative permittivity is diag(n_o², n_o², n_e²).

TARANG's mode solver works in simulation axes: x is the direction of propagation (the mode
plane is normal to x), y the in-plane transverse direction and z the vertical. When each
crystal axis lies along a simulation axis, the permittivity stays diagonal in the simulation
frame, and Tidy3D's ``AnisotropicMedium(xx, yy, zz)`` describes it exactly. That is the case
this module supports:

- **z-cut** (optic axis vertical: z-cut LiNbO3, c-axis AlN or 4H-SiC films, c-plane sapphire):
  (xx, yy, zz) = (o, o, e) whatever the direction in the chip plane, so straight waveguides,
  bends and rings are all exact.
- **x-cut or y-cut** (optic axis in the chip plane), a straight waveguide along a crystal axis:
  for example x-cut along crystal y gives (o, e, o) (a TE mode sees n_e). Exact for a straight
  waveguide. A bend or ring is refused: going round it the propagation direction turns
  through the crystal axes, the permittivity is no longer diagonal in a fixed frame, and the
  resonances depend on the index averaged round the ring, which TARANG does not model yet.

A material key with its orientation is written ``<crystal>@<cut>`` for a z-cut
(``linbo3@z``) and ``<crystal>@<cut>/<axis the light travels along>`` for an x- or y-cut
(``linbo3@x/y``). The bare crystal key (``linbo3``) has no orientation and is refused where a
medium is built, so a crystal is never silently treated as isotropic.

Exposes: CUTS, is_crystal(), split(), oriented(), sim_axes(), check(), describe(), base(),
a_cut().
"""
from __future__ import annotations

CUTS = ("z", "x", "y")          # the crystal axis normal to the chip (z: the optic axis)
AXES = ("x", "y", "z")


def _db() -> dict:
    from tarang.media.medium_helper import _media_database
    return _media_database()


def base(key) -> str:
    """The crystal (or material) key without its orientation."""
    return str(key).split("@", 1)[0].strip().lower()


def is_crystal(key) -> bool:
    """Whether a material key (with or without an orientation) names a uniaxial crystal:
    its media.json entry gives two tables, {"o": ..., "e": ...}."""
    k = base(key)
    if not k or k.endswith(".csv"):
        return False
    return isinstance(_db().get(k), dict)


def split(key) -> tuple[str, str, str | None]:
    """(crystal, cut, propagation) of an oriented key; ValueError when the orientation is
    missing or not one TARANG supports."""
    k = str(key).strip().lower()
    if "@" not in k:
        raise ValueError(
            f"{key!r} is a uniaxial crystal: give its orientation, '{k}@z' for a z-cut (optic "
            f"axis vertical) or '{k}@x/y' for an x-cut with the light along crystal y "
            "([stack] crystal_cut and propagation in a design file)")
    name, orient = k.split("@", 1)
    cut, _, prop = orient.partition("/")
    cut, prop = cut.strip(), (prop.strip() or None)
    sim_axes(cut, prop)                               # validates
    return name, cut, (None if cut == "z" else prop)


def oriented(key, cut: str | None, propagation: str | None = None) -> str:
    """The key with its orientation, for a crystal; any other key unchanged."""
    if not is_crystal(key):
        return str(key)
    if not cut:
        split(base(key))                              # raises the 'give its orientation' error
    cut = str(cut).strip().lower()
    prop = str(propagation or "").strip().lower() or None
    sim_axes(cut, prop)
    return f"{base(key)}@{cut}" if cut == "z" else f"{base(key)}@{cut}/{prop}"


def sim_axes(cut: str, propagation: str | None = None) -> tuple[str, str, str]:
    """Which table ('o' or 'e') each simulation axis sees: (x = along the light, y = in-plane
    across it, z = vertical)."""
    cut = str(cut or "").strip().lower()
    if cut not in CUTS:
        raise ValueError(f"crystal cut {cut!r}: use one of {', '.join(CUTS)} (the crystal axis "
                         "normal to the chip; z = the optic axis vertical)")
    if cut == "z":
        return ("o", "o", "e")
    prop = str(propagation or "").strip().lower()
    if prop not in AXES or prop == cut:
        others = " or ".join(a for a in AXES if a != cut)
        given = (f"{prop!r} is not one of them" if prop else "it is not given")
        raise ValueError(f"{cut}-cut: give the crystal axis the light travels along, "
                         f"{others} (propagation); {given}")
    across = next(a for a in AXES if a not in (cut, prop))
    return tuple("e" if a == "z" else "o" for a in (prop, across, cut))


def check(key, bent: bool) -> tuple[str, str]:
    """('ok' | 'info' | 'error', message) for a material key used in a straight (bent=False)
    or bent/ring (bent=True) simulation."""
    if not is_crystal(key):
        return "ok", ""
    name, cut, prop = split(key)
    if cut == "z":
        return "info", describe(key)
    if bent:
        return "error", (
            f"{name}: {a_cut(cut)} ring or bend is not supported. Going round it the light "
            "travels along different crystal axes, so the index changes round the ring; "
            "TARANG does not model that yet. Use a z-cut (optic axis vertical), or straight "
            "waveguides only.")
    return "info", describe(key)


def a_cut(cut: str) -> str:
    """'an x-cut', 'a y-cut', 'a z-cut'."""
    return f"{'an' if str(cut) == 'x' else 'a'} {cut}-cut"


def describe(key) -> str:
    """One sentence: which index each polarisation sees."""
    name, cut, prop = split(key)
    ax = sim_axes(cut, prop)
    te, tm = ax[1], ax[2]                      # TE: field mostly along y; TM: along z
    word = {"o": "n_o", "e": "n_e"}
    where = ("optic axis vertical (z-cut): every direction in the chip plane is the same, "
             "so rings and bends are exact" if cut == "z" else
             f"{cut}-cut, light along crystal {prop}: straight waveguides only")
    return (f"{name} is uniaxial; {where}. TE modes see mostly {word[te]}, TM modes mostly "
            f"{word[tm]}.")
