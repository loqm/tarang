"""What each figure of a design shows and why it is there, for the GUI's results pages.

``note(name)`` gives ``(title, what, why)`` for a figure file name (``2b_mode_profiles.png``,
``map7_group_index.png``, ``conv_H700_W1000.png``, ...): *what* says what is plotted, *why*
what the design learns from it, or what to look for. A file not in the catalogue gets its
name as the title and no text.
"""
from __future__ import annotations

import re
from typing import Optional

#: (pattern on the file name, title, what is plotted, why it is plotted / what to look for)
CATALOGUE: list[tuple[str, str, str, str]] = [
    # ---- step 2-3: materials and cross-section
    (r"^1_materials", "Material indices",
     "Refractive index of the core, BOX and cladding against wavelength, as fitted for the "
     "solvers, with the tabulated points.",
     "Every later number rests on these curves: check the fit follows the table over the "
     "band, with no wiggles between points."),
    (r"^2_stack", "The stack the solver gets",
     "The cross-section exactly as the mode solver builds it (core, slab or pedestal, BOX, "
     "cladding), before any solve.",
     "A last look that the geometry is what you meant, before the map spends time on it."),
    (r"^design_map", "Design map",
     "Over core height and width: where the pump mode has anomalous dispersion and only one "
     "guided mode of its polarisation (the target region), with D in each cell.",
     "Microcombs need anomalous dispersion; the robust choice sits well inside the target "
     "region, away from its edges."),
    (r"^map1_", "Dispersion D",
     "Group-velocity dispersion D of the pump mode at the pump wavelength over height and width; "
     "the D = 0 contour separates anomalous from normal.",
     "D sets whether bright solitons can form and how broad the comb is; read how fast it "
     "changes across the map."),
    (r"^map2_", "TE–TM splitting",
     "Effective-index difference between the fundamental TE and TM modes.",
     "Where TE and TM come close, they can couple (an avoided crossing) and distort the comb; "
     "near-zero cells are the ones to avoid."),
    (r"^map3_", "Second-mode margin",
     "How far the next mode of the pump's polarisation is below cutoff (or above it, guided).",
     "A guided higher-order mode brings mode crossings and extra loss channels; a positive "
     "margin keeps the ring single-mode at the pump."),
    (r"^map4_|^map5_", "Fabrication sensitivity",
     "How much D changes per nanometre of width (map 4) or thickness (map 5) error.",
     "Fabrication never hits the drawn size; low sensitivity means the chip you get keeps the "
     "dispersion you designed."),
    (r"^map6_", "Robust window",
     "Cells that stay anomalous and single-mode within the fabrication tolerance box around "
     "them.",
     "The cross-section to choose: one whose whole tolerance box stays a target."),
    (r"^map7_", "Group index",
     "Group index n_g of the pump mode.",
     "n_g sets the free spectral range for a given ring radius (FSR = c / (n_g L)) and so the "
     "radius you need for a chosen repetition rate."),
    (r"^map8_", "Nonlinear coefficient",
     "The Kerr nonlinear coefficient γ of the pump mode (scalar estimate from the effective "
     "area).",
     "γ sets the parametric threshold power (P_th ∝ 1/γ); higher γ means a comb at lower pump "
     "power."),
    (r"^map9_", "Confinement",
     "Fraction of the pump mode's power inside the core.",
     "Low confinement means more field at the sidewalls and in the cladding: more scattering "
     "loss and more bend loss."),
    (r"^map10_", "Both polarisations anomalous",
     "Cells where the TE and the TM fundamental modes both have anomalous dispersion.",
     "Useful when you may pump either polarisation, or to know which one the ring favours."),
    (r"^map11_", "Guided modes by family",
     "The guided modes at the pump named from their fields (TE00, TM00, TM10, ...), with how "
     "many there are; a star marks a mode guided on one grid-snapping side only.",
     "Counts by field are honest near cutoff, where labels by rank mislead; every extra family "
     "is a possible mode crossing."),
    (r"^dashboard", "Decision dashboard",
     "Six of the maps side by side.", "An overview to compare the maps at a glance."),
    (r"^D_vs_width|^D_vs_height", "D along one cut of the map",
     "D of the pump mode against width at one height (or against height at one width).",
     "Shows how steeply D moves with the size you control least well."),
    (r"^modes_vs_width|^modes_vs_height", "Effective indices along one cut",
     "Effective index of the fundamental and second-order modes against width (or height), "
     "with the cladding cutoff.",
     "Where a second-order mode crosses the cutoff line it becomes guided: the single-mode "
     "limit of the cross-section."),
    (r"^conv_summary", "Mesh convergence, all checked geometries",
     "Deviation of D from its median against the core cell size, for every checked geometry.",
     "Shows the solver's mesh error is small against the design margins."),
    (r"^conv_", "Mesh convergence",
     "D, n_eff and n_g of the chosen cross-section against the mesh (finer to the right; "
     "ticks: steps per wavelength; the axis label gives the core cell sizes), with the median "
     "and its spread (shaded). The file name and title say how the grid met the core.",
     "The spread is the numerical error bar of every dispersion number in the report."),
    (r"^2_cross_section", "The chosen cross-section",
     "The chosen core with its pump-mode field, at the decision mesh.",
     "The geometry every later stage uses."),
    (r"^2b_mode_profiles", "Mode profiles",
     "Field components of the fundamental TE and TM modes in the cross-section.",
     "Check the pump mode is the one you expect, well confined, with nothing leaking into the "
     "substrate."),
    (r"^finalists_comparison", "Candidates compared",
     "D, mode margin and tolerance of the shortlisted cross-sections side by side.",
     "Why the recommended candidate was chosen over the others."),
    (r"^bend_dispersion", "Dispersion in the bend",
     "D of the candidates in a straight guide and in the ring's bend.",
     "The ring is bent: its dispersion, not the straight guide's, sets the comb."),
    (r"^modes_H\d+_W\d+", "Mode profiles of a candidate",
     "Field components of one candidate's fundamental modes.", "To compare confinement "
     "between candidates."),
    (r"^compare_D_lambda", "D(λ) of the profiled geometries",
     "Dispersion against wavelength over the full band for each profiled geometry.",
     "Where D crosses zero far from the pump, dispersive waves can appear in the comb."),
    (r"^compare_Dint", "Integrated dispersion D_int",
     "D_int/2π = ω_μ − ω_0 − D1 μ of the ring's resonances against wavelength, for each "
     "profiled geometry.",
     "The standard picture of a comb resonator: parabolic and upward means anomalous; zero "
     "crossings mark where dispersive waves sit."),
    (r"^H\d+_W\d+|profile_", "Dispersion profile of one geometry",
     "n_eff, n_g, D and the ring's D_int over the band for one geometry.",
     "The full broadband picture behind the pump-wavelength numbers."),
    # ---- ring and gap
    (r"^3b_bent_mode", "Straight and bent mode",
     "The pump mode in the straight guide and in the ring's bend, side by side.",
     "The bend pushes the mode outwards; a large shift means more radiation loss and a "
     "different coupling than a straight-guide estimate."),
    (r"^3w_bend_loss", "Bend loss",
     "Radiation loss of the bent pump mode against radius.",
     "Picks the smallest radius whose bend loss stays below the material loss."),
    (r"^4a_gap_geometry", "Ring–bus coupler geometry",
     "The 3D simulation of the coupling section (ring arc and bus).",
     "Check the gap, the arc and the monitors before reading the coupling."),
    (r"^4b_gap_coupling", "Coupling against gap",
     "Power coupled from the bus into the ring at each simulated gap, with the fit and the "
     "gaps for critical, under- and over-coupling.",
     "The gap sets the coupling Q: critical coupling for the deepest dip, over-coupling to "
     "extract more comb power."),
    (r"^4c_gap_supermodes", "Coupled-mode check",
     "Even and odd supermodes of the bus and ring cross-section at the gap.",
     "An independent, local estimate of the coupling: it should agree with the 3D FDTD trend."),
    (r"^4d_gap_field", "Field in the coupler",
     "Top view of the field at the gap nearest critical coupling.",
     "Shows the light crossing into the ring, and that no light scatters at the coupler."),
    # ---- gratings, layout, checks
    (r"^5a_grating_geometry", "Grating geometry", "The grating coupler as simulated.",
     "Check the etch, the period and the fibre before reading the spectra."),
    (r"^5b_grating_map", "Grating efficiency map",
     "Coupling efficiency over period and fill factor at the design wavelength.",
     "Shows how wide the high-efficiency ridge is, i.e. how tolerant the grating is."),
    (r"^5c_grating_sensitivity", "Grating sensitivity",
     "Efficiency against fill factor, period and fibre position around the final design.",
     "How much efficiency a fabrication or alignment error costs."),
    (r"^5d_grating_spectrum", "Grating spectrum",
     "Coupling efficiency against wavelength of the final grating, with its peak and 1 dB band.",
     "The peak must sit on the pump; the band must hold the comb lines you want out."),
    (r"^5e_grating_field", "Field of the grating", "The field emitted by the final grating.",
     "Shows the beam leaving towards the fibre and what goes into the substrate."),
    (r"^5f_grating_final", "Final grating", "The final grating as drawn.", "What goes on the mask."),
    (r"^5g_grating_landscape", "Grating landscape",
     "Every simulated grating over period and fill factor.", "The search the design came from."),
    (r"^6_layout", "Layout", "The chip layout (GDS) with zooms on the coupler and the gratings.",
     "Check what goes to the mask."),
    (r"^7a_coupling_vs_wavelength", "Coupling over the band",
     "Ring–bus coupling and resonance depth against wavelength for the chosen gaps.",
     "Coupling grows with wavelength; a ring critically coupled at the pump is over- or "
     "under-coupled elsewhere in the comb."),
    (r"^7b_grating_checks", "Grating tolerance checks",
     "Spectra of the grating with fabrication errors applied, and where the light goes.",
     "The efficiency you can count on after fabrication."),
    (r"^7c_loss_budget", "Loss budget", "Fibre-to-fibre loss, item by item.",
     "Where the light is lost, and how much pump reaches the ring."),
    (r"^7d_grating_angle", "Fibre angle", "Efficiency and peak wavelength against fibre angle.",
     "How precisely the fibre angle must be set."),
    (r"^7e_sidewall", "Sidewall angle",
     "The design's key numbers against the etched sidewall angle.",
     "Real etches are not vertical; this shows how much that matters."),
    (r"^7f_grating_mesh", "Grating mesh check", "Efficiency and peak against the mesh.",
     "The numerical error bar of the grating numbers."),
    (r"^8a_grating_width", "Grating width", "Efficiency against the grating's width.",
     "Picks the width that matches the fibre spot."),
    (r"^8b_taper_length", "Taper length", "Taper loss against length (2D model and 3D EME).",
     "The shortest taper that is adiabatic."),
    (r"^9a_apodise", "Apodisation design",
     "Measured scattering strength and period against fill factor, the tooth list, and the "
     "emitted profile against the fibre beam.",
     "An apodised grating shapes the beam to the fibre mode for higher efficiency."),
    (r"^9b_apodised_spectrum", "Apodised against uniform",
     "Spectra of the apodised and the uniform grating.", "The gain from apodisation."),
    (r"^9c_|^9d_", "Apodised landscape", "The apodised designs simulated, by fibre position.",
     "The search the apodised grating came from."),
    (r"^10a_focusing", "Focusing grating landscape",
     "Estimated 3D efficiency over the tip-to-tooth distance and the tip width.",
     "The compact focusing grating's best geometry."),
    (r"^10b_focusing", "Focusing grating", "Top view of the focusing coupler as drawn.",
     "What goes on the mask."),
    (r"^11a_device_spectrum", "Device spectrum",
     "Fibre-to-fibre transmission of the whole device over the band, with a close-up at the "
     "pump.", "What you should measure on the chip."),
    (r"^11b_device_resonances", "Resonances",
     "Loaded, intrinsic and coupling Q and the dip depth of every resonance.",
     "The Q values that set the comb threshold, across the band."),
    (r"^11a_cutback", "Cutback", "The expected cutback line and the spectra of the structures.",
     "How the propagation loss will be measured from the test waveguides."),
    (r"^12a_edge_facet", "Edge-coupler facet",
     "Coupling against facet width for each fibre spot, and the chosen facet's mode.",
     "Matches the facet mode to the lensed fibre."),
    (r"^12b_edge_taper", "Edge-coupler taper", "Taper loss against length for each shape.",
     "The shortest taper that is adiabatic."),
    (r"^12c_edge_3d", "Edge coupler in 3D",
     "The 3D facet run: the field leaving the facet, coupling against fibre offset, distance "
     "and wavelength, and the facet reflection.", "Alignment tolerance of the edge coupler."),
]


def note(name: str) -> tuple[str, str, str]:
    """(title, what, why) of a figure file name; the name itself and no text if unknown."""
    stem = re.sub(r"\.(png|pdf|svg)$", "", name)
    for pat, title, what, why in CATALOGUE:
        if re.search(pat, stem):
            return title, what, why
    return stem.replace("_", " "), "", ""


def anchor(name: str) -> str:
    """An HTML id for a figure's card."""
    return "fig-" + re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")


def styled(path, style: str):
    """The figure in ``style`` if it has been drawn (``figures_<style>/``), else the figure
    itself."""
    from pathlib import Path
    from tarang.figures import paper_path
    p = Path(path)
    if style in (None, "", "screen"):
        return p
    q = paper_path(p, style)
    return q if q.exists() else p


def caption_of(path) -> Optional[dict]:
    """The caption the paper style moved off the figure (from its _meta.json), if any."""
    import json
    from pathlib import Path
    p = Path(path)
    js = p.with_name(p.stem + "_meta.json")
    if not js.exists():
        return None
    try:
        return json.loads(js.read_text(encoding="utf-8")).get("caption")
    except (OSError, ValueError):
        return None
