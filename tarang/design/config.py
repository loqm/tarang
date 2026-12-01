"""Settings of one design run, read from and written to a TOML file.

Every value has a default chosen from the wavelength, so a first run can accept the
defaults; the file written at the end (``design.toml``) repeats the run exactly. Values
left out of a file are asked for (interactive) or take their default (``--yes``).
"""
from __future__ import annotations

import dataclasses
import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any, Optional


def _f(default=None, help: str = "", unit: str = ""):
    """Dataclass field with a description used for prompts and file comments."""
    if isinstance(default, (list, dict)):
        return field(default_factory=lambda d=default: type(d)(d), metadata={"help": help, "unit": unit})
    return field(default=default, metadata={"help": help, "unit": unit})


@dataclass
class Run:
    name: str = _f("design", "Name of this design (used for file names)")
    goal: str = _f("comb_ring", "What to design: 'comb_ring' (ring resonator for frequency combs, "
                                "with its bus and couplers) or 'loss_test' (test waveguides for "
                                "propagation loss: cutback spirals with couplers)")
    coupling: str = _f("grating", "How light gets on and off the chip: 'grating' (grating "
                                  "couplers, fibre from above) or 'edge' (edge couplers at the "
                                  "chip facets, lensed fibre in the chip plane)")
    wavelength_um: float = _f(1.55, "Design wavelength (the pump)", "um")
    band_um: Optional[float] = _f(None, "Material-fit band half-width (default: 0.13 x "
                                        "wavelength)", "um")
    max_cost_per_run: float = _f(1.0, "Largest cost of any single cloud run",
                                 "FlexCredits")
    max_total_cost: float = _f(10.0, "Budget for all cloud stages together", "FlexCredits")
    workers: int = _f(2, "Parallel processes for local mode solving (about 1.5 GB RAM each)")
    figure_formats: list = _f(["png", "pdf"], "Figure files to write: png (raster), pdf and/or svg "
                                              "(vector, for papers and slides)")
    figure_dpi: int = _f(300, "Resolution of png figures", "dpi")
    figure_styles: list = _f(["screen", "paper"],
                             "Figure looks to draw, any of: 'screen' (as drawn, for the GUI "
                             "and the report: always drawn); 'paper' (IEEE sizes: 3.5 in wide "
                             "for one column of panels, 7.16 in otherwise, 7-9 pt text, dashes "
                             "where colours print as one grey; figures_paper/); 'custom' (the "
                             "paper rules at figure_widths_in; figures_custom/); 'slides' "
                             "(6 / 12 in, 13-18 pt text, thick lines; figures_slides/). Any "
                             "run can be redrawn in other styles later, free (GUI: Figures; "
                             "python -m tarang.figures)")
    figure_style: str = _f("screen", "Before v0.3.0: one figure look. Used only when "
                                     "figure_styles is not in the file (older designs): "
                                     "'screen' then means the screen figures only")
    figure_widths_in: list = _f([3.5, 7.16], "Widths of the 'custom' style: one column of "
                                             "panels, and wider figures (your journal's "
                                             "column and page widths)", "in")
    figure_data: bool = _f(True, "Save each figure's plotted numbers (<name>_data.csv, maps "
                                 "in <name>_data.npz) and its labels, versions and settings "
                                 "(<name>_meta.json) next to it, to redraw it anywhere")
    sim_pictures: bool = _f(True, "Save a picture of the geometry of every cloud simulation "
                                  "(figures/sims/, named like its cloud folder)")


@dataclass
class Materials:
    core: str = _f("si3n4", "Core material: a key in tarang/media/media.json or a path to your own "
                            "CSV (columns wl [um], n, k)")
    box: str = _f("sio2", "Buried oxide under the core (key or CSV path)")
    cladding: str = _f("air", "Top cladding (key or CSV path; air for an air-clad device)")
    handle: str = _f("si_franta", "Silicon wafer under the BOX (grating coupler only; 'none' "
                                  "leaves it out)")


@dataclass
class Stack:
    core_height_um: Optional[float] = _f(None, "Core film thickness if already fixed (e.g. the wafer "
                                               "you ordered); leave empty to map heights", "um")
    box_height_um: float = _f(4.0, "Buried oxide thickness", "um")
    cladding_height_um: float = _f(2.0, "Top cladding thickness (ignored for air)", "um")
    slab_um: float = _f(0.0, "Partial etch: thickness of core material left under and beside "
                             "the core (a rib or ridge waveguide; 0 = etched through to the "
                             "BOX). The core film keeps its full thickness", "um")
    slab_width_um: Optional[float] = _f(None, "Width of that slab, centred under the core "
                                              "(a pedestal of core material); empty = across "
                                              "the whole chip", "um")
    box_recess_um: float = _f(0.0, "BOX etched down this deep beside the core (an oxide window, "
                                   "as in Applied Nanotools' air-clad process); 0 = flat BOX", "um")
    box_undercut_um: float = _f(0.0, "How far that etch reaches back under each core edge (the "
                                     "core stands on a pedestal this much narrower on each side; "
                                     "an isotropic etch: equal to the recess)", "um")
    pedestal_material: str = _f("", "Material of that pedestal (media.json key); empty = the BOX "
                                    "material")
    damascene: bool = _f(False, "Photonic Damascene: the core sits in a trench in the BOX, "
                                "polished flush, so the BOX material is beside it up to its "
                                "top and the top cladding (air if none) above; box_height_um is "
                                "then the oxide under the trench")
    crystal_cut: str = _f("", "For a crystal in the stack (LiNbO3, AlN, 4H-SiC, sapphire): the "
                              "crystal axis normal to the chip. 'z' = the optic axis vertical "
                              "(z-cut LN, c-axis AlN or 4H-SiC, c-plane sapphire), the cut a "
                              "ring design needs; it applies to every crystal in the stack. "
                              "Required when a material is a crystal; ignored otherwise")
    propagation: str = _f("", "x- or y-cut crystals only (straight waveguides, outside the ring "
                              "design): the crystal axis the light travels along")


@dataclass
class CrossSection:
    heights_um: list = _f([], "Core heights to map (default: around the fixed film, or "
                              "0.32-0.58 x wavelength)", "um")
    widths_um: list = _f([], "Core widths to map (default: 0.39-1.16 x wavelength)", "um")
    map_steps: int = _f(50, "Mesh steps per wavelength for the map (>= 50)")
    decision_steps: int = _f(70, "Mesh steps per wavelength for the chosen geometry (>= 70)")
    mesh_ladder: list = _f([50, 60, 70, 80, 90], "Meshes (steps per wavelength) of the mesh "
                                                 "check of the chosen geometry: D is quoted as "
                                                 "their median +/- the largest distance from it")
    pump_mode: str = _f("TE00", "Mode the comb is pumped in (and test waveguides carry): 'TE00' "
                                "or 'TM00'. The map's targets, the check, the ring's dispersion "
                                "and the LLE inputs follow it. At short wavelengths TM00 is often "
                                "anomalous where TE00 is not (map 10)")
    snap_grid: bool = _f(True, "Put grid lines through the four core edges in every mode solve "
                               "(D varies about 4x less from mesh to mesh; false reproduces "
                               "designs made before v0.1.0)")
    snap_sides: int = _f(2, "With snap_grid: 2 solves every cross-section twice, the grid lines "
                            "just inside and just outside the core's faces, and averages them "
                            "(the same D on every computer and steady from mesh to mesh; local "
                            "solves take twice as long); 1 reproduces designs made before v0.1.5")
    tolerance_width_um: float = _f(0.05, "Fabrication tolerance of the width (+/-)", "um")
    tolerance_height_um: float = _f(0.02, "Fabrication tolerance of the film thickness (+/-)", "um")
    stop_after_map: bool = _f(False, "Stop after the map so a candidate can be chosen (the GUI "
                                     "uses this), then run the stage again")
    compare: list = _f([], "Candidates to compare before choosing, as \"HxW\" in um (e.g. "
                           "\"0.7x1.0\"): tolerance box, mode profiles, D over the band and a bend "
                           "each, side by side (local, free)")
    height_um: Optional[float] = _f(None, "Chosen core height (picked from the map)", "um")
    width_um: Optional[float] = _f(None, "Chosen core width (picked from the map)", "um")


@dataclass
class Ring:
    fsr_ghz: float = _f(200.0, "Target free spectral range", "GHz")
    radius_um: Optional[float] = _f(None, "Ring radius (default: from the FSR target and the group "
                                          "index)", "um")
    loss_preset: str = _f("typical_ebl", "Loss values to start from, each from a publication: "
                                         "typical_ebl, annealed_low_loss, state_of_the_art "
                                         "(see the assumptions table); your own values below "
                                         "replace them")
    scattering_loss_db_cm: Optional[float] = _f(None, "Straight-waveguide scattering loss "
                                                      "(default: from loss_preset)", "dB/cm")
    absorption_loss_db_cm: Optional[float] = _f(None, "Material absorption loss (default: from "
                                                      "loss_preset)", "dB/cm")
    bend_check: bool = _f(True, "Bend loss from a local bent-mode solve (free)")


@dataclass
class Gap:
    gaps_um: list = _f([], "Ring-bus gaps to simulate (default: 0.19-0.52 x wavelength)", "um")
    span_angle_deg: float = _f(45.0, "Span of the partial ring simulated next to the bus", "deg")
    over_coupling: float = _f(1.5, "Over-coupling ratio K = Q_int/Q_c for the second gap "
                                   "(1 = critical only)")
    reference: str = _f("ring_port", "How the coupled power is measured: 'ring_port' (power "
                                     "entering the ring arc; no extra run), 'bus_only' (through "
                                     "power relative to a run of the bus alone; one extra run) "
                                     "or 'source' (through power relative to the source; biased "
                                     "by numerical losses on the bus)")
    fine_steps: int = _f(15, "FDTD mesh steps per wavelength in the waveguide")
    coarse_steps: int = _f(10, "FDTD mesh steps per wavelength elsewhere")
    band_points: int = _f(11, "Wavelengths recorded at the ring ports (across +/-8 % of the "
                              "design frequency: coupling against wavelength; 1 = the design "
                              "wavelength only)")
    ring_inner_box_recess_um: float = _f(0.0, "BOX pocket inside the ring (air cut into the BOX "
                                              "by the partial-ring builder; 0 = flat BOX, 0.1 = "
                                              "runs made before Phase 12)", "um")


@dataclass
class Grating:
    etch: str = _f("full", "Grating etch: 'full' (teeth etched through the film, one lithography "
                           "step) or 'partial'")
    etch_depth_um: Optional[float] = _f(None, "Etch depth for a partial etch", "um")
    fiber_angle_deg: float = _f(10.0, "Fibre angle from vertical", "deg")
    fiber_tilt: str = _f("towards", "Which way the fibre beam travels along the grating: "
                                    "'towards' the waveguide (fibres on two holders form a V) or "
                                    "'away' from it")
    mfd_um: float = _f(10.4, "Fibre mode-field diameter", "um")
    fiber: str = _f("", "Fibre the MFD is taken from (tarang/design/fibres.py: 'SMF-28 Ultra', "
                        "'780HP', 'PM780-HP', 'HI 1060', '1060XP'); empty: the MFD is your value")
    n_teeth: int = _f(30, "Number of grating periods")
    width_um: float = _f(12.0, "Grating width (transverse)", "um")
    fill_factors: list = _f([], "Fill factors (tooth / period) to try (default: 0.5-0.9 for a "
                                "full etch, 0.4-0.8 for a partial etch)")
    detuning: list = _f([0.95, 1.0, 1.05], "Period multiples tried per fill factor (of its "
                                           "phase-matched period)")
    periods_um: list = _f([], "Fixed periods to try for every fill factor instead (default: "
                              "use detuning)", "um")
    source_x_um: list = _f([], "Fibre positions on the grating surface to try (default: five "
                               "positions across the grating)", "um")
    min_feature_um: float = _f(0.1, "Smallest tooth or groove your lithography can make", "um")
    bandwidth_um: float = _f(0.1, "Spectrum half-width around the wavelength", "um")
    retune: bool = _f(True, "Retune the period onto the wavelength (then refine fill factor "
                            "and fibre position)")
    centre_peak: bool = _f(True, "Centre the efficiency peak on the wavelength (False: keep the "
                                 "design with the highest efficiency at the wavelength)")
    check_3d: bool = _f(False, "Also simulate the best design in 3D (several times the 2D cost)")
    taper_length_um: float = _f(300.0, "Linear taper from the grating width to the waveguide", "um")
    mesh_scale: float = _f(1.0, "Mesh of every grating FDTD run (1 = 15 cells per wavelength in "
                                "the core, 10 elsewhere; 2 = twice as fine, about 8x the cost of "
                                "a 2D run). Raise it when checks.grating_mesh_ladder shows the "
                                "efficiency still changing (thin films, short wavelengths)")
    boundary: str = _f("pml", "Absorbing boundary of every grating FDTD run: 'pml' (standard), "
                              "'stable_pml' (use when a fine mesh diverges: dispersive media "
                              "reach the boundary) or 'absorber'. A new choice is a new "
                              "simulation, priced first")


@dataclass
class Checks:
    band: bool = _f(True, "Coupling against wavelength (critical and over-coupled gaps; 2 "
                          "cloud runs, none if the gap runs recorded the band)")
    grating_extras: bool = _f(True, "Grating extras (back-reflection into the waveguide, fibre angle "
                                    "+/- tolerance, film thickness and tooth width +/- tolerance, "
                                    "and where the light goes; about 8 small 2D runs)")
    angle_tolerance_deg: float = _f(1.0, "Fibre angle tolerance of your holders (+/-)", "deg")
    angle_sweep_deg: list = _f([], "Fibre angles for the efficiency-against-angle curve of the "
                                   "final grating (one small 2D run each; empty: none)", "deg")
    litho_bias_um: float = _f(0.02, "Lithography width error of teeth and gaps (+/-)", "um")
    mesh_grating: bool = _f(True, "Grating mesh check (final grating again at 1.5x finer mesh; "
                                  "1 small 2D run)")
    grating_mesh_ladder: list = _f([], "Mesh scales for a convergence ladder of the final grating "
                                       "(e.g. 2, 2.5, 3; scale 1 = grating.mesh_scale 1; one 2D "
                                       "run each, costing about scale^3 times a run at scale 1; "
                                       "empty: none)")
    ladder_boundary: str = _f("", "Absorbing boundary of the grating mesh checks (x1.5 and the "
                                  "ladder): empty = the grating's own; 'absorber' when fine "
                                  "meshes diverge with dispersive media in the PML (then the "
                                  "ladder adds its own run at the design mesh)")
    sidewall_sweep_deg: list = _f([], "Sidewall angles for the sweep of the cross-section, ring "
                                      "and ring-bus coupling (90 = vertical, < 90 wider at the "
                                      "bottom; e.g. 85-93; local mode solves, free; empty: none)",
                                  "deg")
    sidewall_grating_deg: list = _f([], "Sidewall angles of the grating teeth for the efficiency "
                                        "check of the final grating (one 2D run each, priced "
                                        "first; empty: none)", "deg")
    sidewall_reference: str = _f("top", "Where the designed widths, gaps and tooth lengths hold "
                                        "when the walls slope: 'top' (the mask edge, what a "
                                        "top-down SEM measures), 'bottom' or 'middle'")
    mesh_gap: bool = _f(False, "Gap mesh check (critical gap again at 1.5x finer mesh; 1 3D "
                               "run, about 5x the cost of a gap run)")
    mode_families: bool = _f(True, "Ring mode families (other guided modes of the bent waveguide "
                                   "and how often they cross TE00; local, free)")


@dataclass
class Taper:
    grating_width_um: Optional[float] = _f(None, "Grating width to use (empty: the width that best "
                                                 "matches the fibre mode)", "um")
    widths_um: list = _f([], "Grating widths for the fibre-overlap curve (empty: 0.8-2.2 x MFD)",
                         "um")
    run_eme: bool = _f(True, "Also check the taper loss with Tidy3D 3D EME (one cloud run, priced "
                             "first; the free 2D model always runs)")
    lengths_um: list = _f([], "Taper lengths for the 3D EME (empty: 10-400 um)", "um")
    max_loss_db: float = _f(0.05, "Largest taper loss accepted when choosing the length", "dB")
    eme_cells: int = _f(120, "EME cells along the taper, graded (more = closer to a smooth "
                             "taper; 30 is not converged)")
    eme_modes: int = _f(20, "Modes per EME cell (even modes only; the wide end guides about 11)")
    use_in_layout: bool = _f(True, "Use this grating width and taper length in the layout")


@dataclass
class Apodise:
    run: bool = _f(False, "Also design an apodised grating (the uniform grating is always designed "
                          "and used unless this is on, checked in FDTD and better)")
    fill_factors: list = _f([], "Fill factors whose scattering strength is measured (empty: 0.5 "
                                "up to the largest the smallest feature allows)")
    verify: bool = _f(True, "Check the apodised design in 2D FDTD (5 small runs for the period "
                            "scale and fibre position, then 3 with the peak centred)")
    min_trench_um: Optional[float] = _f(None, "Narrowest trench between teeth that the full etch "
                                              "clears (empty: grating.min_feature_um)", "um")
    max_teeth: int = _f(60, "Most teeth of the apodised grating")
    prefer: str = _f("efficiency", "What 'better than the uniform grating' means: 'efficiency' "
                                   "(higher at the design wavelength) or 'bandwidth' (wider 1 dB "
                                   "band, at most 0.5 dB lower at the design wavelength)")
    ramp_check: bool = _f(False, "Also try the linear fill-factor ramp of Marchetti et al. (Sci. "
                                 "Rep. 7, 16670, 2017) as a second recipe (about 15 small 2D runs)")
    reflection_check: bool = _f(True, "Also simulate how much light the kept apodised grating "
                                      "reflects back into the waveguide (one small 2D run; the "
                                      "whole-device model uses it for the ripple)")
    use_in_layout: bool = _f(True, "Use the apodised grating in the layout when it beats the "
                                   "uniform one")


@dataclass
class Focus:
    run: bool = _f(False, "Also design a focusing grating (curved teeth focus the light into the "
                          "waveguide; a few-um slab replaces the long taper)")
    teeth: str = _f("best", "Teeth along the axis: 'uniform', 'apodised', or 'best' (apodised when "
                            "it was checked and beats the uniform grating)")
    tip_widths_um: list = _f([], "Waveguide tip widths to try at the focus (empty: 1-4 x the "
                                 "waveguide width)", "um")
    max_half_angle_deg: float = _f(20.0, "Largest half-angle of the light cone at the tip (wider "
                                         "cones are less well described by the model)", "deg")
    check_3d: bool = _f(False, "Check the focusing grating in 3D FDTD (one run, priced first; "
                               "several FlexCredits)")
    mesh_steps: int = _f(12, "Mesh cells per wavelength in the core for the 3D check (12: about "
                             "1 FC; 15 matches the 2D design, about twice the cost)")
    use_in_layout: bool = _f(True, "Make the focusing grating the main coupler (loss budget, "
                                   "layout figure); the GDS has both in any case")


@dataclass
class Edge:
    fiber_mfd_um: float = _f(3.5, "Mode-field diameter of the lensed fibre's spot (1/e^2 intensity "
                                  "diameter at the focus)", "um")
    mfd_tolerance_um: float = _f(0.5, "Spread of the spot size (+/-; datasheet tolerance)", "um")
    fiber: str = _f("", "Fibre the spot size is taken from, for a cleaved (not lensed) fibre at "
                        "the facet (as [grating] fiber); empty: your lensed fibre's spot")
    facet_widths_um: list = _f([], "Facet widths for the overlap map (empty: from the waveguide "
                                   "width to 2 x the MFD)", "um")
    facet_width_um: Optional[float] = _f(None, "Facet width used (empty: the recommended one)", "um")
    profiles: list = _f(["linear", "parabolic", "power"], "Taper shapes to compare: 'linear', "
                                                          "'parabolic' (width^2 grows linearly) and "
                                                          "'power' (width grows as s^m)")
    power_exponent: float = _f(0.6, "Exponent m of the 'power' taper, w = w_wg + (w_facet - w_wg) "
                                    "s^m with s = 0 at the waveguide (m < 1: fast near the "
                                    "waveguide, slow near the facet)")
    profile: Optional[str] = _f(None, "Taper shape used (empty: the one that reaches the accepted "
                                      "loss in the shortest length)")
    lengths_um: list = _f([], "Taper lengths for the 3D EME (empty: 5-300 um)", "um")
    taper_length_um: Optional[float] = _f(None, "Taper length used (empty: the shortest below the "
                                                "accepted loss)", "um")
    max_loss_db: float = _f(0.05, "Largest taper loss accepted when choosing the length", "dB")
    run_eme: bool = _f(True, "Check the taper loss with Tidy3D 3D EME (one cloud run per shape, "
                             "priced first; the free 2D model always runs)")
    eme_cells: int = _f(80, "EME cells along the taper, graded")
    eme_modes: int = _f(12, "Modes per EME cell (even modes only)")
    check_3d: bool = _f(True, "Simulate the facet in 3D FDTD (one small run, priced first): "
                              "coupling for any fibre offset, spot size and distance, and the facet "
                              "reflection")
    mesh_steps: int = _f(15, "Mesh cells per wavelength in the core for the 3D facet run")
    offset_um: float = _f(1.0, "Fibre offsets for the alignment tolerance (+/- in y and z)", "um")
    facet_straight_um: float = _f(20.0, "Straight section at the facet width between the chip "
                                        "edge and the taper (room for the dicing and polishing "
                                        "position error)", "um")
    facet_overhang_um: float = _f(10.0, "How far the waveguide continues past the chip-edge line "
                                        "into the dicing lane", "um")
    chip_length_um: float = _f(5000.0, "Chip length along the waveguides (facet to facet)", "um")
    chip_width_um: float = _f(5000.0, "Chip width across the waveguides", "um")
    dicing_lane_um: float = _f(100.0, "Width of the dicing lane drawn outside each facet", "um")
    pitch_um: float = _f(127.0, "Smallest spacing between neighbouring waveguides at a facet",
                         "um")
    chip_layer: list = _f([99, 0], "GDS [layer, datatype] of the chip outline (not etched)")
    lane_layer: list = _f([98, 0], "GDS [layer, datatype] of the dicing lanes (not etched)")


@dataclass
class Assumptions:
    n2_m2_w: Optional[float] = _f(None, "Kerr index of the core (default: the core material's "
                                        "published value, tarang/media/materials.json; "
                                        "Si3N4 2.4e-19)", "m^2/W")
    dn_dT_core_per_K: Optional[float] = _f(None, "Thermo-optic coefficient of the core (default: "
                                                 "the core material's published value; Si3N4 "
                                                 "2.45e-5)", "1/K")
    gamma_model: str = _f("source", "Nonlinear coefficient: 'source' (2 pi n2 / (lambda A_eff) "
                                    "with A_eff defined as in the paper the n2 comes from, so "
                                    "the n2 gives back the gamma that paper measured; the "
                                    "default from v0.3.0), 'vectorial' (Afshar and Monro 2009 "
                                    "with each material's n2: for a bulk-measured n2) or 'core' "
                                    "(2 pi n2 / (lambda A_eff), A_eff from |E|^2, as before "
                                    "v0.2.0). All three are written to the LLE inputs.")
    n2_convention: str = _f("", "Mode-area convention of your n2 value: 'transverse' (A_eff "
                                "from |E_t|^2, Agrawal), 'all-field' (|E|^2), 'vectorial' or "
                                "'bulk' (empty: the registry's for the core material, else "
                                "'transverse')")
    dn_dT_box_per_K: Optional[float] = _f(None, "Thermo-optic coefficient of the BOX (default: the "
                                                "BOX material's published value; SiO2 0.95e-5)",
                                          "1/K")


@dataclass
class Measured:
    source: str = _f("", "Where your measured values come from (chip, method, date); shown as "
                         "their source in the report")
    q_intrinsic: Optional[float] = _f(None, "Measured intrinsic Q of the ring at the design "
                                            "wavelength (from a fit of a resonance); replaces "
                                            "the assumed propagation loss")
    propagation_loss_db_cm: Optional[float] = _f(None, "Measured straight-waveguide propagation "
                                                       "loss (cutback); replaces the assumed "
                                                       "scattering + absorption loss", "dB/cm")
    coupler_loss_db: Optional[float] = _f(None, "Measured insertion loss of one coupler (from the "
                                                "reference waveguide: half its fibre-to-fibre "
                                                "loss); shown next to the simulated one", "dB")
    keys: list = _f([], "Other settings that hold measured values (e.g. stack.core_height_um "
                        "from ellipsometry); the report gives them the source above")


@dataclass
class Layout:
    bus_length_um: float = _f(400.0, "Straight bus length between the tapers", "um")
    tone: str = _f("structure", "Polygon tone ('structure': polygons are the core; 'trench': "
                                "they are the etched trenches around it, positive resist)")
    trench_width_um: float = _f(3.0, "Trench width for tone = 'trench'", "um")
    waveguide_layer: list = _f([1, 0], "GDS [layer, datatype] of bus waveguides")
    ring_layer: list = _f([1, 0], "GDS [layer, datatype] of the ring")
    taper_layer: list = _f([1, 0], "GDS [layer, datatype] of the grating tapers")
    grating_layer: list = _f([1, 0], "GDS [layer, datatype] of the grating teeth")
    coupler: str = _f("auto", "Couplers drawn on the mask: 'auto' (the best one designed, with "
                              "the focusing grating beside it when designed), 'uniform', "
                              "'apodised', 'focusing', or 'all' (every kind designed, side by side)")
    reference: bool = _f(True, "Also draw a straight waveguide with the same couplers (no ring): "
                               "measuring it gives the coupler loss to divide out")
    gap_offsets_um: list = _f([], "Extra ring variants with the gap changed by these amounts "
                                  "(e.g. -0.05, 0.05: fabrication may shift the gap)", "um")
    grating_tooth_bias_um: list = _f([], "Extra grating test structures (grating, waveguide, "
                                         "grating) with every tooth longer by these amounts and "
                                         "the trenches shorter by the same, the period unchanged "
                                         "(e.g. -0.02, -0.01, 0.01, 0.02: lithography bias)", "um")
    grating_period_offsets_um: list = _f([], "Extra grating test structures with the period "
                                             "changed by these amounts at the same fill factor "
                                             "(e.g. -0.01, 0.01: moves the peak wavelength)",
                                         "um")


@dataclass
class Waveguides:
    lengths_cm: list = _f([0, 1, 2, 4], "Cutback lengths (0 = the straight reference; longer "
                                        "ones are drawn as spirals)", "cm")
    coupler_scatter_db: float = _f(0.3, "Scatter of the measured coupling from one structure to "
                                        "the next (fibre placement, cleanliness)", "dB")
    target_precision: float = _f(0.1, "Relative precision wanted on the measured loss (0.1 = 10 %)")
    bend_radius_um: Optional[float] = _f(None, "Smallest bend radius of the spirals (empty: the "
                                               "smallest whose bend loss is below a tenth of the "
                                               "expected propagation loss)", "um")
    bend_radii_um: list = _f([], "Bend radii to check (empty: 5-100 um, scaled with the "
                                 "wavelength)", "um")
    spiral_gap_um: float = _f(4.0, "Gap between neighbouring turns of a spiral", "um")


@dataclass
class Device:
    run: bool = _f(True, "Model the whole device (free, local): fibre-to-fibre transmission of "
                         "grating + taper + bus + ring + taper + grating from the stages' results")
    reflections: bool = _f(True, "Include the couplers' back-reflection (Fabry-Perot ripple "
                                 "between the two couplers: the gratings' reverse runs, or the "
                                 "facets of an edge-coupled chip)")
    zoom_fsr: float = _f(1.5, "Half-width of the close-up around the pump, in ring FSRs")


# Settings added after a run was made, with the value that reproduces that run exactly.
# If a run folder already has results for the stage and its design.toml lacks the setting,
# the legacy value is used (so saved simulations stay valid), and the stage's settings key
# leaves it out (so the stage is not repeated).
#: [assumptions] gamma_model choices (tarang.design.lle)
GAMMA_MODELS = ("source", "vectorial", "core")

LEGACY = {"cross_section": {"snap_grid": False, "pump_mode": "TE00", "snap_sides": 1},
          "stack": {"slab_um": 0.0, "slab_width_um": None, "box_recess_um": 0.0,
                    "box_undercut_um": 0.0, "pedestal_material": "", "damascene": False,
                    "crystal_cut": "", "propagation": ""},
          "checks": {"angle_sweep_deg": [], "grating_mesh_ladder": [], "sidewall_sweep_deg": [],
                     "sidewall_grating_deg": [], "sidewall_reference": "top",
                     "ladder_boundary": ""},
          "grating": {"mesh_scale": 1.0, "boundary": "pml"},
          "layout": {"grating_tooth_bias_um": [], "grating_period_offsets_um": []},
          "gap": {"ring_inner_box_recess_um": 0.1, "band_points": 1},
          "apodise": {"prefer": "efficiency", "ramp_check": False},
          "focus": {"mesh_steps": 12}}

SECTIONS = {"run": Run, "materials": Materials, "stack": Stack, "cross_section": CrossSection,
            "ring": Ring, "gap": Gap, "grating": Grating, "checks": Checks, "taper": Taper,
            "apodise": Apodise, "focus": Focus, "edge": Edge, "waveguides": Waveguides,
            "layout": Layout, "device": Device, "assumptions": Assumptions,
            "measured": Measured}


@dataclass
class DesignConfig:
    run: Run = field(default_factory=Run)
    materials: Materials = field(default_factory=Materials)
    stack: Stack = field(default_factory=Stack)
    cross_section: CrossSection = field(default_factory=CrossSection)
    ring: Ring = field(default_factory=Ring)
    gap: Gap = field(default_factory=Gap)
    grating: Grating = field(default_factory=Grating)
    checks: Checks = field(default_factory=Checks)
    taper: Taper = field(default_factory=Taper)
    apodise: Apodise = field(default_factory=Apodise)
    focus: Focus = field(default_factory=Focus)
    edge: Edge = field(default_factory=Edge)
    waveguides: Waveguides = field(default_factory=Waveguides)
    layout: Layout = field(default_factory=Layout)
    device: Device = field(default_factory=Device)
    assumptions: Assumptions = field(default_factory=Assumptions)
    measured: Measured = field(default_factory=Measured)
    given: set = field(default_factory=set, repr=False, compare=False)   # "section.key" read from a file

    # ---- file I/O ------------------------------------------------------------------- #
    @classmethod
    def load(cls, path: Path | str) -> "DesignConfig":
        # utf-8-sig: Windows PowerShell 5 and some editors start UTF-8 files with a
        # byte-order mark, which the TOML reader would reject.
        data = tomllib.loads(Path(path).read_text(encoding="utf-8-sig"))
        cfg = cls()
        for sec_name, sec_cls in SECTIONS.items():
            values = data.pop(sec_name, {})
            known = {f.name: f for f in fields(sec_cls)}
            unknown = set(values) - set(known)
            if unknown:
                raise SettingsError(f"[{sec_name}] has unknown setting(s) {sorted(unknown)} in {path}")
            sec = getattr(cfg, sec_name)
            hints = _hints(sec_cls)
            for key, value in values.items():
                value = _typed(f"[{sec_name}] {key}", value, hints.get(key), path)
                setattr(sec, key, value)
                cfg.given.add(f"{sec_name}.{key}")
        if data:
            raise SettingsError(f"Unknown section(s) {sorted(data)} in {path}")
        if "run.figure_styles" not in cfg.given:
            # a file from before v0.3.0: its one style (none: the screen figures only, the
            # default then) becomes the list, so saving the file again keeps exactly the
            # figures it made
            cfg.run.figure_styles = (figure_styles(cfg) if "run.figure_style" in cfg.given
                                     else ["screen"])
        return cfg

    def save(self, path: Path | str) -> Path:
        path = Path(path)
        lines = ["# TARANG design settings. Rerun exactly with:",
                 f"#     python -m tarang.design --config {path.name}",
                 "# Delete a line to be asked for it again; values without a line take their default.",
                 ""]
        for sec_name in SECTIONS:
            sec = getattr(self, sec_name)
            lines.append(f"[{sec_name}]")
            for f in fields(sec):
                value = getattr(sec, f.name)
                unit = f" [{f.metadata['unit']}]" if f.metadata.get("unit") else ""
                lines.append(f"# {f.metadata['help']}{unit}")
                if value is None or value == []:
                    lines.append(f"# {f.name} =")
                else:
                    lines.append(f"{f.name} = {_toml_value(value)}")
            lines.append("")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines), encoding="utf-8")
        return path

    def section_dict(self, *names: str) -> dict[str, Any]:
        return {n: dataclasses.asdict(getattr(self, n)) for n in names}


def _hints(sec_cls) -> dict:
    import typing
    return typing.get_type_hints(sec_cls)


def _typed(where: str, value, hint, path):
    """``value`` as the type its setting expects; a SettingsError naming the setting when it
    cannot be (a word where a number belongs, a number where a list belongs)."""
    import typing
    if hint is None:
        return value
    args = typing.get_args(hint)
    if typing.get_origin(hint) is typing.Union:          # Optional[X]
        hint = next(a for a in args if a is not type(None))
    want = {float: "a number", int: "a whole number", bool: "true or false",
            str: "text in quotes", list: "a list in [ ]"}.get(hint)
    if want is None:
        return value
    ok = value
    if hint is float:
        ok = float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else None
    elif hint is int:
        if isinstance(value, int) and not isinstance(value, bool):
            ok = value
        elif isinstance(value, float) and value.is_integer():
            ok = int(value)
        else:
            ok = None
    elif not isinstance(value, hint):
        ok = None
    if ok is None:
        raise SettingsError(f"{where} = {value!r} in {path}: expected {want}.")
    return ok


def _toml_value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(float(v)) if isinstance(v, float) else str(v)
    if isinstance(v, str):
        return '"' + v.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_toml_value(x) for x in v) + "]"
    raise TypeError(f"Cannot write {v!r} to TOML")


# ---- plausible values ---------------------------------------------------------------- #
class SettingsError(ValueError):
    """A setting that cannot be right (shown as a message, not a traceback)."""


#: lengths (µm) a design cannot sensibly go beyond; a value outside is nearly always a
#: unit slip (nanometres typed into a micrometre setting)
RANGES_UM: dict[str, tuple[float, float, str]] = {
    "stack.core_height_um": (0.02, 5.0, "Film thickness"),
    "stack.box_height_um": (0.1, 20.0, "BOX thickness"),
    "cross_section.height_um": (0.02, 5.0, "Core height"),
    "cross_section.width_um": (0.05, 20.0, "Core width"),
    "cross_section.heights_um": (0.02, 5.0, "Core heights to map"),
    "cross_section.widths_um": (0.05, 20.0, "Core widths to map"),
    "edge.fiber_mfd_um": (0.5, 20.0, "Lensed-fibre spot (MFD)"),
    "grating.mfd_um": (1.0, 30.0, "Fibre mode-field diameter"),
}


def range_problem(dotted: str, value) -> str:
    """'' if ``value`` (a number, a list of numbers or None) is plausible for the setting,
    otherwise why not, with the micrometre value meant if nanometres were typed."""
    if dotted not in RANGES_UM or value is None or value == []:
        return ""
    lo, hi, what = RANGES_UM[dotted]
    for v in (value if isinstance(value, (list, tuple)) else [value]):
        try:
            v = float(v)
        except (TypeError, ValueError):
            return f"{what}: {v!r} is not a number in µm"
        if not lo <= v <= hi:
            hint = (f"; did you mean {v / 1000:g} µm ({v:g} nm)?" if v > hi and lo <= v / 1000 <= hi
                    else "")
            return f"{what} {v:g} µm is outside {lo:g}–{hi:g} µm (the setting is in µm){hint}"
    return ""


def figure_styles(cfg: "DesignConfig") -> list[str]:
    """The figure styles of a design, 'screen' first: ``[run] figure_styles`` when the file
    has it (or for a new design), else the older ``figure_style`` (a file from before
    v0.3.0, which keeps exactly the figures it made: 'paper' -> screen and paper; a file
    with neither: screen only)."""
    from tarang.figures import STYLES
    if "run.figure_styles" in cfg.given or "run.figure_style" not in cfg.given:
        got = cfg.run.figure_styles               # (load() fills it in for older files)
        got = [got] if isinstance(got, str) else list(got or [])
    else:
        got = [cfg.run.figure_style]
    return ["screen"] + [s for s in STYLES if s in got and s != "screen"]


def implausible(cfg: "DesignConfig") -> dict[str, str]:
    """{"section.key": why} for every setting outside its plausible range."""
    out = {}
    from tarang.figures import STYLES
    if cfg.run.figure_style not in STYLES:
        out["run.figure_style"] = f"one of {', '.join(STYLES)}"
    fs = cfg.run.figure_styles
    fs = [fs] if isinstance(fs, str) else list(fs or [])
    bad = [s for s in fs if s not in STYLES]
    if bad:
        out["run.figure_styles"] = (f"{', '.join(map(repr, bad))} not a figure style: a list "
                                    f"of {', '.join(STYLES)}")
    w = list(cfg.run.figure_widths_in or [])
    if len(w) != 2 or not all(isinstance(x, (int, float)) for x in w) or \
            not (1.0 <= w[0] <= w[1] <= 20.0):
        out["run.figure_widths_in"] = "two widths in inches, one column first (1-20 in)"
    for dotted in RANGES_UM:
        sec, key = dotted.split(".")
        msg = range_problem(dotted, getattr(getattr(cfg, sec), key))
        if msg:
            out[dotted] = msg
    m = cfg.measured
    if m.q_intrinsic is not None and m.propagation_loss_db_cm is not None:
        out["measured.q_intrinsic"] = ("Measured Q_i and measured propagation loss are both set: "
                                       "keep one (each gives the ring's loss).")
    if m.q_intrinsic is not None and not 1e3 <= float(m.q_intrinsic) <= 1e10:
        out["measured.q_intrinsic"] = (f"Measured Q_i = {m.q_intrinsic:g}: an intrinsic Q is "
                                       "between 1e3 and 1e10 (e.g. 1.2e6).")
    if m.propagation_loss_db_cm is not None and not 0 < float(m.propagation_loss_db_cm) <= 100:
        out["measured.propagation_loss_db_cm"] = (
            f"Measured loss {m.propagation_loss_db_cm:g} dB/cm: give a value above 0 and at most "
            "100 dB/cm.")
    if m.coupler_loss_db is not None and not 0 <= float(m.coupler_loss_db) <= 60:
        out["measured.coupler_loss_db"] = (f"Measured coupler loss {m.coupler_loss_db:g} dB: a "
                                           "loss per coupler in dB, 0 to 60 (e.g. 5.5).")
    for k in m.keys:
        sec, _, key = str(k).partition(".")
        if sec not in SECTIONS or key not in {f.name for f in fields(SECTIONS[sec])}:
            out["measured.keys"] = f"measured.keys: {k!r} is not a setting (section.key)."
    pm = str(getattr(cfg.cross_section, "pump_mode", "TE00")).strip().upper()
    if pm not in ("TE00", "TM00"):
        out["cross_section.pump_mode"] = (f"Pump mode {cfg.cross_section.pump_mode!r}: use "
                                          "TE00 or TM00.")
    gm = str(getattr(cfg.assumptions, "gamma_model", "source"))
    if gm not in GAMMA_MODELS:
        out["assumptions.gamma_model"] = (f"gamma_model {gm!r}: use 'source', 'vectorial' or "
                                          "'core'.")
    from tarang.design import fibres
    for sec in ("grating", "edge"):
        name = str(getattr(getattr(cfg, sec), "fiber", "") or "")
        if name and name != fibres.OWN and name not in fibres.FIBRES:
            out[f"{sec}.fiber"] = (f"Fibre {name!r}: choose one of {', '.join(fibres.FIBRES)}, "
                                   "or leave it empty and give the MFD yourself.")
    out.update(crystal_problems(cfg))
    from tarang.media.materials import N2_CONVENTIONS
    nc = str(getattr(cfg.assumptions, "n2_convention", "") or "")
    if nc and nc not in N2_CONVENTIONS:
        out["assumptions.n2_convention"] = (f"n2_convention {nc!r}: use one of "
                                            f"{', '.join(N2_CONVENTIONS)}, or leave it empty.")
    return out


CRYSTAL_ROLES = (("materials", "core"), ("materials", "box"), ("materials", "cladding"),
                 ("stack", "pedestal_material"))


def crystals_in(cfg) -> list[str]:
    """The crystal materials of the stack (see tarang.media.crystal), in role order."""
    from tarang.media import crystal
    out = []
    for sec, key in CRYSTAL_ROLES:
        k = str(getattr(getattr(cfg, sec), key, "") or "")
        if k and crystal.is_crystal(k) and crystal.base(k) not in out:
            out.append(crystal.base(k))
    return out


def crystal_problems(cfg) -> dict[str, str]:
    """{"stack.crystal_cut": why} when a crystal's orientation is missing or not one a ring
    design supports."""
    from tarang.media import crystal
    names = crystals_in(cfg)
    if not names:
        return {}
    cut = str(getattr(cfg.stack, "crystal_cut", "") or "").strip().lower()
    which = ", ".join(names)
    if not cut:
        return {"stack.crystal_cut": (
            f"{which} is a uniaxial crystal: set [stack] crystal_cut. 'z' (the optic axis "
            "vertical: z-cut LN, c-axis AlN, c-plane sapphire) is the cut a ring design "
            "supports.")}
    if cut not in crystal.CUTS:
        return {"stack.crystal_cut": f"crystal_cut {cut!r}: use 'z' (the optic axis vertical)."}
    if cut != "z":
        return {"stack.crystal_cut": (
            f"{which}: {crystal.a_cut(cut)} ring is not supported. Going round a ring the light travels "
            "along different crystal axes, so the index changes round it; TARANG does not "
            "model that yet. A ring design needs crystal_cut = 'z'. (x- and y-cut straight "
            "waveguides can be solved with the dispersion-mapping tools.)")}
    return {}


def material_key(cfg, key):
    """The key the solvers use for a material of this design: a crystal gets its orientation
    ('linbo3' -> 'linbo3@z'); every other key is returned unchanged."""
    from tarang.media import crystal
    if key is None or not crystal.is_crystal(key) or "@" in str(key):
        return key
    try:
        return crystal.oriented(key, getattr(cfg.stack, "crystal_cut", "") or None,
                                getattr(cfg.stack, "propagation", "") or None)
    except ValueError:              # no or bad orientation: implausible() reports it, and the
        return key                  # medium builder refuses the bare crystal key


def profile_of(cfg):
    """The cross-section profile of the design settings ([stack] slab, recess, undercut,
    pedestal, damascene); the default profile (a plain strip) when none is set."""
    from tarang.waveguide.dispersion_mapping.profile import Profile
    st = cfg.stack
    return Profile(slab_um=float(st.slab_um or 0.0),
                   slab_width_um=(None if st.slab_width_um in (None, "") else float(st.slab_width_um)),
                   recess_um=float(st.box_recess_um or 0.0),
                   undercut_um=float(st.box_undercut_um or 0.0),
                   pedestal=str(material_key(cfg, st.pedestal_material or "") or ""),
                   trench=bool(getattr(st, "damascene", False)))
