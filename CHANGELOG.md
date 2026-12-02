# Changelog

All notable changes to TARANG are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and version numbers follow
[Semantic Versioning](https://semver.org/) (before 1.0, a minor release may contain
breaking changes; they are announced here first).

## [Unreleased]

## [0.3.1] - 2026-12-02

A test fix. No code, result, stage key or figure changes.

### Changed
- **The plot editor's empty-recipe test no longer compares files byte for byte.** It
  failed in some CI runs and not others on Python 3.13 (Windows and Ubuntu), and on a
  Windows laptop: matplotlib's tight crop of the same figure can come out a few pixels
  wider or taller from one save to the next in a process that has drawn other figures
  before. The test now checks that an edit with an empty recipe gives the base style's
  image to within its crop (`test_an_empty_recipe_gives_the_base_style`).

### Known issue
- **A figure's crop can differ by a few pixels between saves of the same figure.** Only the
  white margin around a figure changes; what is drawn, and every number, stays the same. The
  cause lies in how matplotlib measures text for the tight crop; it will be fixed once found.

## [0.3.0] - 2026-12-02

TARANG v0.3.0: γ in the convention its n₂ was measured with, uniaxial crystals (LiNbO₃,
AlN, 4H-SiC, sapphire) with the optic axis along a chip axis, more materials and fibre
presets, Damascene waveguides, a literature validation of TARANG for any material at paper
settings, figures drawn in several styles at once, and a plot editor. The pump mode is now
followed across the band, and Tidy3D is limited to 2.12. Existing designs keep their stage
keys and figures; the layout, device and report stages run again for the new γ (local,
free).

### Added
- **Several figure styles at once:** `[run] figure_styles` (a list: `screen`, `paper`,
  `custom`, `slides`).
  - New designs draw screen and paper.
  - The screen figure is always drawn. Each ticked style is drawn from a copy of the figure
    as drawn, into its own folder (`figures_paper/`, …), with the same numbers.
  - The GUI's style select box is now a row of check boxes, and each figure card has a tab
    per drawn style.
  - `python -m tarang.figures restyle <design> --style paper slides` redraws into several
    styles.
  - The map tools receive the list as `TARANG_FIGURE_STYLES`.
- **Plot editor** (GUI: **Edit a figure**; `tarang.figures.edit`, `apply_recipe`, `Recipe`).
  - **What it does:** redraws one kept figure with a recipe of changes to how it looks, with
    a live preview.
  - **What a recipe can change:**
    - the base style, size, dpi and formats;
    - the text size and panel letters;
    - the line palette (TARANG's, colour-blind safe, greyscale, matplotlib sets);
    - the colour map, reversed or not;
    - per panel: limits, log or linear scales, colour limits, title and axis labels, legend
      place;
    - per series: shown or hidden, and its legend name.
  - **What it writes:** `figures_edited/<name>.png|pdf|svg` and `<name>_edit.json`, the
    recipe with its source and the series it hid.
  - **What it never changes:** the numbers, or the kept figure itself.
  - **Bad recipes** are refused with the reason: limits not finite or reversed, a log axis
    over non-positive values, an unknown panel, series, palette or colour map.
  - **Re-apply** (GUI button; `python -m tarang.figures reapply <design>`) draws every saved
    edit again after a stage ran again. `python -m tarang.figures edit <figure> --recipe
    <json> [--style paper]` edits one figure from a terminal.
  - **Unreadable kept figures:** one kept with another matplotlib version that cannot be
    read says so, with both versions, and says to rerun its stage.
- **The report uses an edited figure** wherever one was saved, with "(edited: see
  `figures_edited/<name>_edit.json`)" under it.
- **Uniaxial crystals with the optic axis along a chip axis**: LiNbO₃ (Zelmon 1997), AlN
  (Pastrňák 1966), 4H-SiC (Wang 2013) and sapphire (Malitson 1972), each with its ordinary
  and extraordinary table (`media.json`: `{"o": ..., "e": ...}`), built as a diagonal
  `td.AnisotropicMedium` for the orientation (`tarang/media/crystal.py`). z-cut (optic axis
  vertical) is exact everywhere, rings and 3D included; x- or y-cut straight waveguides are
  exact; an x- or y-cut bend or ring is refused before anything is built. Keys carry the
  orientation: `linbo3@z`, `linbo3@x/y`; a bare crystal key is refused.
- **`[stack] crystal_cut`** (and `propagation`): required when a material of the stack is a
  crystal; the GUI and new designs write `"z"`. A crystal without it, or an x- or y-cut in a
  ring design, is refused when the design loads, with the reason. In the keys only when the
  stack holds a crystal: every existing design's keys are unchanged.
- The Materials step shows both indices of a crystal and which one each polarisation sees
  (a material-check note, with "χ⁽²⁾ not modelled"); the GUI's material caption gives n_o
  and n_e, and a crystal cut selector appears with its notice.
- **SU-8** (Microchem SU-8 3000 datasheet) as a cladding.
- **Literature rows on crystals**: AlN (Liu et al., Nat. Commun. 2021: c-axis AlN on
  sapphire, TM00 ring, measured D₂) and x-cut LiNbO₃ (Fergestad et al., arXiv:2312.17108:
  measured GVD of TE00 and TM00 at two widths); new kind `gvd` (β₂ of a straight waveguide:
  agrees within 20 % or the paper's stated scatter); rows take `crystal_cut`,
  `propagation` and `sidewall_deg`.
- **Fibre presets** (`tarang/design/fibres.py`; `[grating] fiber`, `[edge] fiber`): SMF-28
  Ultra, 780HP, PM780-HP, HI 1060 and 1060XP with their datasheet MFD and tolerance. Picking
  one in the grating or edge step fills in its MFD for the design wavelength (editable),
  with a note when the datasheet lists the MFD at another wavelength or the design
  wavelength is outside the fibre's range. A label only: stage keys are unchanged. The
  example designs name their fibre.
- **Materials** (each from the refractiveindex.info database, sources in
  `tarang/media/data/SOURCES.md`): `si3n4_pecvd` (Beliaev 2022), `tio2_ald` (Siefke 2016),
  `al2o3_ald` (Rodriguez de Marcos), `hfo2` (Franta 2015), `as2s3` (Rodney 1958), `ingap`
  (Ferrini). No Kerr index is recorded for them yet: TARANG asks for yours.
- **Damascene waveguides** (`[stack] damascene`; `Profile.trench`; `--trench`): the core in
  a trench of the BOX, polished flush, the top cladding (or air) above, in every local mode
  solve and every 3D run. Offered as a shape in the GUI's first step.
- **Effective areas** (`nonlinear.overlaps` returns `areas_um2`: transverse, all-field and
  Poynting), cached in `results/nonlinear_overlaps.json` (version 2; older files are solved
  again, locally).
- **Literature comparison for any material** (`validation/literature/`): each row carries its
  own core, BOX, cladding and thickness, Damascene trench, slab and bend; new kinds `mode`
  (n_g, n_eff, A_eff), `gamma` and `dw` (dispersive waves of a bent ring); values a paper
  does not state are each computed (`options`), and such a row can only be "consistent with
  the stated values"; D₂ bands from the film ±10 nm and the core index ±0.01; an FSR check
  where the paper gives the radius; a README table and a parity figure from one run. Rows
  for GaP (Wilson 2020), AlGaAs (Chang 2020) and Ta₂O₅ (Zhang 2026, Black 2021) join the
  Si₃N₄ ones; Liu 2018 device A is now solved as a Damascene waveguide, not bracketed.
  Dispersive-wave rows use 60 wavelengths (`--dw-points`) and save the n_eff curve.
- **Literature comparison progress and provenance**
  (`validation/literature/compare.py`). A time-stamped line as each row, option and solve
  starts and ends, with its duration and a rough estimate of the time left. The broadband
  solves of the dispersive-wave rows report each chunk (`broadband.solve_profile(...,
  progress=)`). Each saved row records what produced it (`run`: TARANG version and commit,
  Tidy3D, Python, machine, mesh, dispersive-wave wavelengths, start and end time).
- **Literature comparison in parallel** (`compare.py --workers N`): a row's options, or for
  a row with one option the solves of its uncertainty band, run in N processes at once, with
  the same results as one process (default 1; about 4 GB each at 70 steps). A worker killed
  for lack of memory makes that row run again with one process, and the run goes on.
- **Literature validation at paper settings:** all 19 rows of `validation/literature/`
  computed at 70 steps per wavelength on this release: 13 of 19 agree or are consistent with
  the values the papers state (isotropic platforms 11 of 14, uniaxial crystals 2 of 5). The
  table, the parity figure and notes on each row that disagrees are in
  `validation/literature/README.md`; the results and their provenance in
  `validation/literature/v0.3.0/`.

### Changed
- **`[run] figure_style` (one style) is kept only for design files from before v0.3.0.**
  Such a file is read as that style beside the screen figure (`"paper"` -> screen and
  paper; `"screen"` -> screen only), and saving it again writes the same list, so older
  designs draw exactly what they did. Figure settings are in no stage key.
- **With styles ticked, the screen figure's numbers** (`_data.csv`, `_meta.json`) are
  written beside it too, not only in the styled folders.
- One index helper (`medium_helper.index_of`) for mesh sizes, mode-search targets and
  cutoffs: for a crystal its largest axis; for every other medium exactly the value used
  before.
- **γ in the n₂ source's convention** (`[assumptions] gamma_model = "source"`, the new
  default; `tarang/design/gamma.py`). A published n₂ is γ_measured × A_eff / k₀ for the area
  its authors used, so it gives back the measured γ only with that area. The registry now
  records each n₂'s area convention (`n2_convention`: transverse, all-field, vectorial or
  bulk), whether the source states it (`n2_convention_basis`), and the waveguide where its γ
  was measured when the source gives one (`n2_calibration`). The default γ is
  2π n₂ / (λ A_eff) with that area (transverse |E_t|² for every waveguide-measured n₂ in the
  registry: stated for GaP, assumed and so marked for Si₃N₄, Ta₂O₅ and AlGaAs). The
  v0.2.0 vectorial γ (`gamma_model = "vectorial"`) and the core-only form (`"core"`) are
  written beside it in `lle/lle_inputs.json` (`gamma_models`) and the report, with their
  spread as the model uncertainty; for GaP the vectorial value is also recalibrated to
  Wilson et al.'s measured γ. Why: with a waveguide-measured n₂ the vectorial overlap counts
  the high-index enhancement twice (GaP: measured 240 ± 60 /(W·m); source convention 229,
  vectorial 395). The layout, device and report stages run again (local, free); no other
  stage key changes. `[assumptions] n2_convention` gives your own n₂'s convention.
- **The fibre MFD's source** in the assumptions table: a grating MFD other than SMF-28's
  10.4 µm was labelled with SMF-28's datasheet; it now reads "your value (design.toml)", or
  the datasheet of the fibre you picked.

### Fixed
- **Tidy3D limited to 2.12** (`tidy3d>=2.12,<2.13`, was `<3`). Tidy3D 2.13.0 needs the
  separate `tidy3d-extras` package for a local mode solve with a bend radius. Without it,
  every bend and ring check fails ("requires 'tidy3d-extras'"), and a fresh install picked
  2.13. Plain 2.12.2 solves bends locally.
- **The pump mode is followed across the band, not re-picked at each wavelength.** Both
  the point solver (`dispersion_mapping.core`) and the broadband solver picked the
  highest-index TE- or TM-like mode separately at every wavelength. Where TM00 hybridises
  with TE10 and the TE fraction crosses 0.5 inside the band, that pick jumps between the two
  branches, and the jump becomes a spike in the dispersion. x-cut LiNbO₃ along z, 1.85 ×
  0.6 µm, gave β₂ = 1.3 × 10⁵ fs²/mm. Now:
  - TE00 and TM00 are identified at the pump. TM00 is the highest mode other than TE00
    with a TE fraction below 0.6, so at a TM00–TE10 mixture it is the upper branch, on both
    snapping sides.
  - Each mode is then followed. The point solver uses Tidy3D's field-overlap tracking
    (`ModeSortSpec(track_freq="central")`). The broadband solver solves in chunks, so it
    follows the curve's continuation together with the TE fraction (`follow_pump`). A
    crossing of two pure modes keeps the pump polarisation.
  - Pure modes give exactly the old curves.
  - The record keeps how hybrid each pump mode is (`mix_TE0`, `mix_TM0`: 0 pure, 0.5 an
    even mixture). The literature comparison marks a row whose pump mode is hybrid
    (`hybrid`, `pump_mix`).
- **Broadband solves no longer grow in memory with the number of wavelengths**
  (`broadband.solve_profile(..., chunk=6)`): the wavelengths are solved a few at a time and
  only n_eff, the TE fraction and the area are kept, so a bent-ring band of 60 wavelengths
  at 70 steps per wavelength needs about the memory of one solve (≈3.5 GB). Each wavelength
  is its own eigenproblem: the results are the same, to the last digit.
- **A bent broadband solve could follow a slab or cladding mode instead of the ring's own
  mode** (`broadband.solve_profile`). The fundamental mode was the highest-index mode of its
  polarisation. In a bent solve, light in a slab across the chip (a pedestal or rib) or in
  the cladding outside the ring has its index referred to the radius R, so it can show a
  higher n_eff than the ring mode, mostly at long wavelengths. Now only modes with at least
  half of the largest core power share are candidates, then the highest n_eff wins; the
  core share is recorded (`core_share_TE0` / `_TM0`). Found on Black et al. 2021 (Ta₂O₅,
  50 nm pedestal, R 21.25 µm): above 2.05 µm the old choice jumped to slab modes, which
  moved the computed dispersive waves. The design stages use the straight broadband solve
  and strips without a slab, where the ring mode was already the highest: unchanged.

## [0.2.0] - 2026-11-29

TARANG for any isotropic material, not Si3N4 only: materials from refractive-index data, the
full-vectorial nonlinear coefficient, rib, recessed and pedestal cross-sections, a GUI that
explains every input and figure, figures in any style from the same results, and the
pre-v0.1.0 names removed. Existing designs keep their results: no stage key changes, so
nothing reruns.

### Added
- **Full-vectorial nonlinear coefficient** (`[assumptions] gamma_model = "vectorial"`, the
  default; `tarang/waveguide/dispersion_mapping/nonlinear.py`): γ of Afshar and Monro,
  Opt. Express 17, 2298 (2009), Eq. 39, with each material's n₂ where the field is, from one
  local mode solve of the pump mode at the design's mesh, snapping and profile (saved in
  `results/nonlinear_overlaps.json`, reused while those stay the same). It sets the LLE
  inputs (`gamma_per_W_m`, pyLLE's `gamma`) and the threshold (n₂/A_eff = γλ/2π); the
  core-only 2πn₂/(λA_eff) is written beside it, with each material's share. For the 1550 nm
  and 780 nm Si₃N₄ designs γ is 1.378 and 1.377 times the core-only value (1.797 and 14.52
  /(W·m) against 1.304 and 10.55), so their thresholds are 27 % lower; silica's n₂ adds
  0.08 %. `gamma_model = "core"` reproduces earlier versions. Only the layout, device and
  report stages are repeated (local); the cross-section, ring, gap and cloud stages keep
  their keys. The layout stage now also reruns when `n2_m2_w` changes.
- **Guided modes by family**: each mode at the pump is named from its field (dominant
  transverse component and its nodes across width and height); records carry
  `guided_total`, `guided_families` and `guided_one_side`, shown with the TE/TM counts.
  For the ANT window cross-sections (H 400 nm, 780 nm): W 0.50 um TE00, TM00 and TM10 just
  at its cutoff (guided on one snapping side only, flagged); 0.55 um TE00, TM00, TM10;
  0.60 um TE00, TM00, TM10, TE10.
- **Cross-section profile** (`[stack]`, all optional, default off;
  `tarang/waveguide/dispersion_mapping/profile.py`): a partial-etch slab of core material
  (`slab_um`; across the chip for a rib, or `slab_width_um` wide for a pedestal such as the
  50 nm tantala one of Black et al. 2021), and a BOX recess with undercut and its own
  pedestal material (`box_recess_um`, `box_undercut_um`, `pedestal_material`), the oxide
  window of Applied Nanotools' air-clad process. Built in one place
  (`build_sim(..., profile=)`) and used by every local mode solve: map, check, mesh check,
  broadband profiles, ring bends, test waveguides and the edge stage's taper. New faces
  get grid lines like the core's. The sweep, broadband and convergence tools take
  `--slab`, `--slab-width`, `--recess`, `--undercut` and `--pedestal`; records carry the
  profile (`profile`) and results of different profiles are kept apart. Checked against
  the ANT window scan of 26 Nov 2026: for all 12 points and both snapping sides the
  profile builds the same grid and the same permittivity in every cell as the scan's
  script, so its values hold.
- **Cross-section profile in the 3D cloud runs** (`profile.apply_3d`): the ring-bus gap
  (under the ring and the bus; also the full- and half-ring builders), the taper (EME),
  the edge facet and the focusing grating (under the waveguide, the slab and every tooth).
  Each core feature is copied into the layer below, its outline moved in by the undercut
  (a ring's radii, a bus's width, a taper's polygon), and holes such as the inside of a
  ring moved out by as much; a finite slab is drawn the same way, moved out to its width.
  The mesh override reaches 0.1 µm below the recess floor, which gets a grid line. With a
  profile the gap stage leaves out the ring-hole BOX pocket, and the bus-only reference
  drops the ring's pedestal with the ring. A plain strip leaves every simulation, and so
  every cloud fingerprint, as it was. The 2D grating runs are uniform across the width,
  so the lateral profile does not enter them.
- **Stack preview**: before any solve, the cross-section stage prints the layer stack and
  draws it (`figures/2_stack.png`) from the simulation the mode solver gets, cell by cell.
  The chosen cross-section's figure (`2_cross_section`) is drawn the same way instead of
  as a sketch.
- **Material registry** (`tarang/media/materials.json`, read by `tarang.media.materials`).
  For every material key it records, where published and each with its source: the Kerr
  index n2, the thermo-optic coefficient dn/dT, the band gap and the measured transparency
  window. A value not recorded is `null`, never borrowed from another material.
- **Tantala** (`ta2o5`): ion-beam-sputtered Ta2O5, the Sellmeier fit of Black et al.,
  Opt. Lett. 46, 817 (2021), tabulated over 0.5-5 µm (`Black_Ta2O5_Sellmeier.csv`); n2 and
  dn/dT from Jung et al., Optica 8, 811 (2021).
- **Gallium phosphide** (`gap`): the temperature-dependent Sellmeier equation of Wei et al.,
  Opt. Mater. Express 8, 485 (2018), at 295 K over 0.7-12.5 µm; n2 from Wilson et al.,
  Nat. Photonics 14, 57 (2020); band gap 2.26 eV (indirect).
- **Al0.2Ga0.8As** (`al0.2ga0.8as`): the model of Gehrsitz et al., J. Appl. Phys. 87, 7825
  (2000), at 296 K over 0.8-3 µm (below the direct gap); n2 and dn/dT from Chang et al.,
  Nat. Commun. 11, 1331 (2020).
- **`tarang.media.index_models`**: the published formulas behind these three tables;
  `python -m tarang.media.index_models` writes them again, and the tests check each
  shipped file against its formula byte for byte.
- **Material checks** in the materials stage (`tarang/design/material_checks.py`): the band
  against each material's transparency window; one- and two-photon absorption across the
  core's band gap; which side of a resonance is thermally self-stable (sign of dn/dT); a
  missing n2 or dn/dT; a value of yours far (> 20 %) from the published one; the Si3N4 loss
  presets used for another core; a core whose index is not above its surroundings. They are
  printed, written to `tables/materials_checks.csv` and listed in the report. None stops
  the design.
- **GUI: material pickers and cross-section shape** (step 1). Core, BOX and top cladding
  are picked from the material registry, each with its index at the design wavelength, n₂
  and transparency window (a warning when the wavelength is outside it); *other* takes any
  media.json key or CSV. A new section 5 chooses the cross-section shape (strip, rib, strip
  on a slab of core material, strip on a BOX pedestal with undercut and pedestal material)
  with a live drawing of the stack; a shape that cannot be built is shown and blocks Save.
- **GUI ready to use on its own.** A (?) help text on every input, choice and check box (a
  test keeps it so); a **Help** view (left, also before any design exists): getting started,
  a glossary, every cited work with a link (`tarang/references.json`, 35 works, each with what
  TARANG takes from it), and this installation's versions to paste into a bug report. The
  worked example designs ship with the package (`tarang/design/templates/`), so **New
  design → Start from** works from an installed TARANG.
- **Command-line programs:** `tarang-gui`, `tarang-design`, `tarang-figures`, `tarang-info`
  (each also `python -m ...`). `python -m tarang.info` prints versions, the optional parts
  installed and where the Tidy3D key comes from (never the key); `--references` lists the
  cited works.
- **Engineering:** a lint job (pinned ruff, errors only) and Python 3.13 in the test matrix;
  `license = "MIT"` and the 3.13 classifier in the package metadata; GitHub issue forms (bug
  report asks for `python -m tarang.info`), `SECURITY.md`; the installed-package check also
  checks the shipped examples, references and programs.
- **Figure styles, and redrawing in any style later.** `run.figure_style` takes `screen`,
  `paper` (IEEE), `custom` (the paper rules at `run.figure_widths_in`) or `slides` (16:9,
  13-18 pt, thick lines). Every figure is kept as drawn (`<name>_fig.pickle`), so
  `figures.restyle` (`python -m tarang.figures restyle <design> --style ...`, or the GUI's
  **Figure style** and **Redraw**) draws a whole design again in another style from the same
  numbers, free. A styled run writes the screen figure too, for the GUI and the report.
- **Results pages in the GUI:** every figure in a card with what it shows and why it is
  there (`tarang/gui/figure_notes.py`, for every figure TARANG draws), the paper caption,
  and its numbers and labels to download; a contents list with smooth scrolling where a
  step has many figures; the figure style picked above the figures.
- **Mode-family map** (`map11_mode_families.png`): the guided modes at the pump by family
  from their fields, for records from v0.2.0 on.
- **`grating_variants_apodised.csv`:** every tooth of every apodised mask variant as drawn.

- **Two more example designs** (`examples/`, also offered under **New design** in the GUI):
  `design_ta2o5_1064.toml`, a Ta2O5 ring at 1064 nm with grating couplers (index from
  Black et al. 2021, n2 from Jung et al. 2021, HI 1060 fibre; the film thickness left open,
  so the map covers heights and widths), and `design_sin1550_rib.toml`, a Si3N4 rib
  waveguide at 1550 nm (800 nm film, 150 nm slab).

### Changed
- **Paper figures at IEEE sizes and readable in greyscale** (`run.figure_style = "paper"`):
  3.5 in for one column of panels and 7.16 in otherwise (was 3.4 and 7 in), text 7-9 pt by
  role (was 6-8.5); where a panel's labelled lines have colours that print as nearly the
  same grey (luminance within 0.15; the Okabe-Ito blue, vermilion, green and purple all do),
  each colour gets its own dash, legend included. Screen figures are unchanged.
- **Material-neutral text** (audit L1-L10, V5, H5): the GUI's title, drawings and film
  labels, plot titles, the benchmark text and the docstrings no longer call every core
  Si3N4; the absorption note follows the core's material family; the mesh-convergence plots
  take the core's own index (the table's when the fit fails), never Si3N4's 1.996.
- **One mesh-index rule for "cells per wavelength in the core"**
  (`tarang.geometries._modes.mesh_index`): 2.0 for cores up to n = 2.1, the core's own
  index above it. The ring and gap geometries read an attribute fitted media do not have
  and always fell back to 2.0, and the focusing check assumed 2.0: right for Si3N4, but a GaP
  or AlGaAs core got cells about 50 % larger than asked. Si3N4 and Ta2O5 simulations, and
  their cloud fingerprints, are unchanged.
- **Default map and gap ranges follow the index contrast**: scaled by
  sqrt(2² − n_box²) / sqrt(n_core² − n_box²) when that is below 0.85 (GaP 0.51, AlGaAs 0.47),
  so a high-index core's anomalous region is inside the default map. Si3N4 and Ta2O5 keep
  the ranges of earlier versions.
- **Command-line `--n2`** (`report`, `maps`): defaults to the published n₂ of the records'
  core (`tarang/media/materials.json`) instead of Si3N4's, and asks for it when none is
  recorded.
- **No silent fall-backs**: the whole-device stage needs the cross-section's group index
  (it used 2.0 when missing); the report's threshold needs the ring's wavelength (it used
  1550 nm).
- **Designs without a profile are unchanged**: no simulation, settings key, command or
  result record changes (the new settings at their defaults are left out of the keys).
- **`[assumptions] n2_m2_w`, `dn_dT_core_per_K` and `dn_dT_box_per_K` default to the
  registry's value for the chosen core and BOX** instead of fixed Si3N4 and SiOx numbers,
  so a Ta2O5 (or any other) core no longer inherits Si3N4's Kerr index silently. For Si3N4
  on SiO2 the values are the old defaults exactly (2.4e-19 m^2/W, 2.45e-5 /K, 0.95e-5 /K):
  every number of a Si3N4 design is unchanged, and design files that set them keep them.
  For a material whose value is not recorded (your own CSV, for example) the stage that
  needs it stops with a message naming the setting, instead of using Si3N4's. The
  assumptions table shows each value's source.

### Removed
- **The pre-v0.1.0 names**, as announced in v0.1.0. Since v0.1.0 they worked with a
  `DeprecationWarning`; now using one stops with an error that names its replacement
  (`TypeError` for a keyword, `AttributeError` for an attribute, `ImportError` for a class,
  `ValueError` for a nested-sampler key), for example: `keyword argument 'wavelength0' was
  renamed 'wavelength_um' in TARANG v0.1.0, and the old name was removed in v0.2.0; use
  'wavelength_um'.` In the grating coupler the old `substrate_medium` / `substrate_height`
  point to `handle_medium` / `handle_height` (the Si handle), never to the BOX. The full
  list is in [Upgrading from pre-0.1.0 code](#upgrading-from-pre-010-code).
- **`port_buffer_um`** of `geometries.resonator_arc.get_active_simulation`: use
  `input_monitor_distance_um`, `output_monitor_distance_um` and
  `source_boundary_offset_um`; the error says so.

### Fixed
- **A rib waveguide counted its slab's modes as guided.** With a slab across the chip
  (`[stack] slab_um`, no `slab_width_um`), the slab's own modes (n_eff between the BOX index
  and the slab's TE index) were counted as guided modes of the core, so every rib looked
  multimode and the map showed no target region. A mode now counts as guided only above the
  slab's fundamental TE index plus 0.001 (`Profile.lateral_cutoff`; below the slab index a
  mode leaks sideways into the slab, TM-like modes included: Webster et al., IEEE Photon.
  Technol. Lett. 19, 429 (2007); the solved slab modes sit up to about 1e-4 above the
  analytic index). Records of a rib keep the slab index as `n_slab_TE`, and `n_cut` is
  that value plus 0.001. Strips,
  pedestals (a finite slab) and BOX recesses are unchanged, and so is every stage key: a
  rib map made with phase B to E code is recounted when its cross-section stage runs again.
- **Mesh-check figures mixed up one- and two-sided grid snapping.** A geometry checked
  with the grid snapped onto the core faces (one solve, as before v0.1.5) and snapped
  two-sided (the mean of lines just inside and just outside) got the same legend label in
  `conv_summary` and wrote the same `conv_H…_W….png`, the second over the first; runs of
  different cross-section profiles did too. Each series now says how the grid met the core;
  the one-sided file is `…_snap1side.png` when a two-sided run of the same geometry exists
  (a design that has only one keeps its file name), a profile adds its tag, and
  `mesh_band.csv` and `convergence_table.csv` gain `snap_sides` and `profile` columns.
- **Mesh-check figures for papers.** The panels run over the steps per wavelength, evenly
  spaced, the axis label giving the range of cell sizes (against the cell size, 1/steps,
  the fine end's ticks ran together); no point labels, which the paper style hid when they spilled
  over a panel; the shaded spread no longer fills the whole panel; points of
  `conv_summary` below 0.01 % are drawn hollow and named in the legend, and its axis label
  is shorter.
- **Text that did not fit in the slide style.** An axis label longer than its panel (a
  colour bar's) is made smaller, down to the style's tick size; a panel title wider than the
  figure is wrapped, then made smaller. The D colour bars drop ", clipped" (the arrow
  shows values below the scale), and contour labels no longer cut a gap into their line.
- **Maps in a greyscale print.** The regimes of the design map (normal, target, multimode)
  printed as three nearly equal light greys, and the red–blue D scale is dark at both ends
  in grey. Normal dispersion now carries a `//` hatch in every map and cut that shows it
  (the design map's two panels, map 1, map 10, the D cuts), multimode `\\`, and maps 2, 3,
  6 and 10 hatch the regions their colours alone would not tell apart in grey; the hatch is
  drawn light over dark cells. `figures.patch_grey_clashes` finds legend regions that would
  print alike.
- **Maps 1–3 were not kept for restyling**: a contour label made by a function could not be
  saved with the figure. They are now kept like every other figure.
- **`grating_variants.csv` for apodised gratings.** The table gave the uniform grating's
  tooth, trench and period for every variant, while the apodised variants on the mask
  scale each tooth's position and widen each tooth. Rows now carry `kind`; apodised rows
  give the bias, period offset and position scale, with the teeth in their own file from
  the same function the GDS uses. A variant that closes a trench now stops the step instead
  of drawing overlapping teeth.
- **The gap's supermode check with a cross-section profile** (since the profile was
  added in this release): the two-core cross-section kept the one core's recess and
  pedestal at y = 0, which is under the gap, not under either core. The profile is now
  built under each core (`profile.apply(..., y0=(-s/2, s/2))`). Plain strips unchanged.
- **Two-sided snapping averaged different modes near cutoff.** The mode lists of the two
  snapping sides were averaged rank by rank; where a mode is just above cutoff on one side
  and absent on the other, two different modes were averaged into one. For the ANT scan at
  W 0.50 um, d = 0 (H 400 nm, 780 nm) TM10 (1.4682, one side) and a TE01 below cutoff
  (1.4513, other side) became a 'second guided TE mode' at 1.4598 (guided_TE 2 against 1
  at 0.55 um). Modes are now paired by family and nearest n_eff; a mode found on one side
  keeps its own values and is flagged (`one_side`). Only the higher-order mode lists and
  guided counts can change; the fundamental modes, D, n_g, A_eff and every other number
  are computed as before. Maps solved before v0.2.0 keep their records; a new solve (or
  `--redo cross_section`) uses the pairing.
- **Mesh-check figures of unsnapped runs said "snapped".** `convergence.py` read the
  snapping flag from the last field of a group's key, which held the number of snap sides
  (never 0), so every run was labelled snapped. It now reads the flag itself; snapped
  runs, as every design since v0.1.0, are labelled as before.
- **README and CITATION.cff after the arXiv update (1cf1772).** 400 non-breaking spaces
  had replaced ordinary spaces, 357 of them inside code blocks, so commands copied from the
  README failed in the shell; they are spaces again. In `CITATION.cff` the URLs had become
  Markdown links and the arXiv identifier used a type the CFF 1.2.0 schema does not have,
  so GitHub could not offer "Cite this repository"; the URLs are plain again and the
  preprint is identified by its DOI, 10.48550/arXiv.2611.16469. A new test
  (`tests/test_v020_repo_hygiene.py`) guards both.
- **Dispersion maps with no anomalous point no longer crash.** The colour scale of the D map
  (`maps.py`: the design map and map 1) was set by the largest positive D; when every D was
  negative (e.g. an oxide-clad 800 nm film pumped at 780 nm) it became zero, matplotlib
  refused it ("vmin, vcenter, and vmax must be in ascending order") and the cross-section
  stage stopped with a traceback instead of "No target geometry". Such a map is now scaled
  to twice its least normal D (`d_colour_limit`). Maps with an anomalous point are drawn
  exactly as before.
- **A diverged edge-coupler facet run is no longer used.** The 3D FDTD facet run of the
  edge stage was read without the divergence check that every other FDTD result gets
  (v0.1.4), so a diverged run would have been analysed as if it were physical. It is now
  read through the same check (`checks._load`): reported with the link to its record and
  left out, and the butt-coupling estimate stands instead. Runs that did not diverge give
  the same results as before.

### Documentation
- Corrected the description of two-sided grid snapping: on Tidy3D's Yee grid the field
  samples that lie on a snapped face belong to the components parallel to that face; the
  normal component sits half a cell away (checked with `Simulation.epsilon_on_grid`). The
  wording is fixed in `snapping.py`, `docs/USER_GUIDE.md`, `validation/mesh_study/mesh_study.py`
  and the 0.1.5 notes below. Documentation only: no change to code or results.

## [0.1.5] - 2026-11-04

Fixes found in the 1550 and 780 nm paper runs. The fixes merged as v0.1.4 (never tagged)
are part of this release and marked (v0.1.4).

### Added
- **`[cross_section] snap_sides`** (default 2; `--snap-sides` of the `sweep`, `convergence`
  and `broadband` tools; `solve_point(..., snap_sides=)`): two-sided grid snapping, see
  Fixed. Designs computed before keep 1 (`config.LEGACY`) until it is set to 2; every record
  carries `snap_sides`, and two-sided records keep both sides' D, n_g and n_eff
  (`snap_split`). Local solves take twice as long.
- **`[grating] boundary`** (`GratingConfig.boundary`, v0.1.4): the absorbing boundary of
  every grating FDTD run, `pml` (default, as before), `stable_pml` or `absorber`. The default
  builds exactly the simulations of earlier versions, so nothing saved is run again; another
  choice is a new simulation (cache names end in `_spml` / `_abs`) and is priced first. The
  3D focusing grating uses the same boundary.
- **`[checks] ladder_boundary`** (v0.1.5): the boundary of the grating mesh checks (x1.5 and
  the ladder); empty = the grating's own. The 780 nm runs at 38 and 45 cells per wavelength
  diverged with `pml` and again with `stable_pml`: Tidy3D reports the dispersive media (SiN,
  oxide, Si handle) inside the PML, which a stable PML does not cure. Tidy3D advises the
  adiabatic absorber there. With a boundary other than the grating's, the ladder also runs
  the design mesh, so every rung differs from the others in the mesh alone; the table has a
  `boundary` column. Note: with its default 40 layers (about half a wavelength at these
  meshes) the absorber reflects a little. On the 780 nm grating the spectrum then shows
  lobes about 15 nm apart (+/-0.07 in efficiency) that the stable PML does not; averaged over
  one lobe period, the two boundaries agree to 0.2 dB and the finest two meshes to 0.01 dB.
  Compare spectra, not single-wavelength values, across boundaries.
- `validation/mesh_study/` (v0.1.4, extended in v0.1.5): `mesh_study.py` (D against the mesh
  for the paper's 0.2 um dispersion band and for a band scaled to the wavelength) and
  `platform_check.py` (n_eff at the nine fit wavelengths and the fitted materials, to 9
  decimals, to compare two computers number by number; both sides and their mean since
  two-sided snapping, `reference_linux_50steps_two_sided.txt`).

### Fixed
- **D no longer depends on rounding: two-sided grid snapping** (v0.1.5). The local mode
  solver gives every field sample one material (no sub-pixel averaging). With the grid lines
  snapped exactly onto the core's faces (`snap_grid`, since v0.1.0), the samples of the field
  components parallel to a face lie on it, and whether they get the core or the cladding
  was decided by
  the last bits of floating-point coordinates: a 1e-12 um change of the width moved n_eff of
  the 780 nm core by 3e-3, the same code gave D = 198.8 ps/(nm km) at 50 steps on Linux and
  235.3 on Windows (grids identical to 1e-13 um), and the 780 nm mesh ladder read 235, 198,
  198, 193, 219 (median +/- 37). Each snapped solve is now the mean of two, the lines
  1e-6 um inside and 1e-6 um outside every face: the two err in opposite directions by
  about the same amount (780 nm core at 50 and 60 steps: inside 240.4 and 233.5, outside
  150.7 and 158.7, mean 195.5 and 196.1). Applies to the map, the check and its mesh
  ladder, the ring's dispersion profile, the sidewall sweep and the sidewall coupling's
  supermodes. The 90 deg point of the sidewall coupling sweep, solved on the faces while the
  sloped walls cross cells, was the one most exposed. Designs keep their results until
  `cross_section.snap_sides = 2` is set; then the cross-section and every stage after it
  run again (local solves; cloud runs come from the cache).
- **Diverged runs are reported and never used** (v0.1.4). A result whose solver reported
  divergence raises `SimulationDivergedError` (with the task link) instead of being read;
  the checks stage leaves it out with a message. Before, a diverged grating run lost its
  mode-monitor data and the mesh ladder dropped it without a word (the 780 nm table showed 3
  meshes of 5). Failed ladder meshes are listed under the table and in
  `tables/grating_mesh_ladder_failed.csv`.
- **Centring the grating's peak may not cost efficiency** (v0.1.5). Step D moves the period
  until the efficiency peak sits on the design wavelength. On the 780 nm grating the peak
  hardly follows the period (about 2 nm per 10 nm of period instead of about 14: a rippled,
  strongly reflecting grating, -6.6 dB back into the waveguide), so the step ended at 22.8 %
  at 780 nm while step B had 33.8 %. If centring costs more than 0.5 dB at the design
  wavelength, the design with the higher efficiency there is now kept, with a message.
  `--redo grating` applies it to a finished design (its cloud runs come from the cache).
- **Sidewall coupling decay from gaps spread over 0.2 um** (v0.1.5). The coupled-mode decay
  rate of the sidewall sweep was taken from the two design gaps, 38 nm apart on the 1550 nm
  design, so a 2 % error in one supermode split moved it by 0.6 /um: 90° read 6.17 /um
  against 5.57 and 5.49 at 89° and 91°, and K at 91° came out above 1. It now comes from a
  fit over the critical gap +/-0.1 um (at most +/-40 %): 5.57, 5.54 and 5.50 /um at 89°, 90°
  and 91°, K below 1 at 91°. The supermode splits themselves still scatter by about 2 % with
  the mesh; that scatter, not the fix of v0.1.4, was the cause. Results are solved again
  (free, local) by `--redo checks`.
- **A price-only run no longer overwrites a finished design** (v0.1.5). When a stage leaves
  priced runs undone, its earlier results are kept (marked to run again) and the stages after
  it are not run (they are priced once those runs exist). Before, the 780 nm price-only run
  replaced the grating's results by an empty design and rewrote the layout, the
  `parameters.json` the MATLAB builders read, the loss budget and the report without a
  grating.

### Changed
- **Sloped walls snapped at mid-height** (v0.1.4): one grid line per wall at mid-height plus
  the core's faces, instead of both corners. It did not move the 90° point (see the coupling
  fix above); sloped-wall results carry `snap_walls = "mid"`.

## [0.1.3] - 2026-11-02

From the 780 nm paper run: a grating mesh that converges for thin films, the sidewall
angle, grating variants on the mask, and a fix for the 3D focusing grating.

### Added
- **Sloped sidewalls** (`tarang.geometries.sidewall`). The mode solver's cross-section
  (`build_sim`, `solve_point`, the `sweep` tool's `--sidewalls` and `--sidewall-ref`), the
  coupler supermodes and the grating teeth (`GratingConfig.sidewall_deg`) can now have
  walls at any angle (90° = vertical). Each wall moves sideways by H / tan α; the widths,
  gaps and tooth lengths hold at the top (the mask edge), the bottom or mid-height. Vertical
  walls build exactly the simulations of earlier versions, so nothing cached is run again.
- **Sidewall sweep** (checks stage). `[checks] sidewall_sweep_deg` (free, local mode solves):
  n_g, D and the guided modes of the chosen core, the ring's FSR and D₂, and the ring–bus
  coupling (the gap stage's FDTD fit scaled by the coupled-mode ratio to 90°: K at the
  designed gaps and the gap that would be critical) at each angle.
  `[checks] sidewall_grating_deg` (one 2D run each, priced first): the final grating with
  trapezoidal teeth. `sidewall_reference` = top (default), bottom or middle. Figure
  `7e_sidewall`, tables `sidewall_*.csv`, a report section. Both examples sweep 85-93°.
- **Grating mesh setting and convergence ladder.** `[grating] mesh_scale` (default 1: 15
  cells per wavelength in the core, as before) sets the mesh of every grating run;
  `[checks] grating_mesh_ladder` runs the final grating at finer meshes (figure
  `7f_grating_mesh`, table `grating_mesh_ladder.csv`) to choose it. The 780 nm example has
  the ladder [2, 2.5, 3]: at its default mesh its 350 nm film and 170 nm trenches span only
  13 and 7 cells, and a 1.5x finer mesh moved the efficiency by +1.2 dB.
- **Grating variants on the mask.** `[layout] grating_tooth_bias_um` (teeth longer by these
  amounts, period unchanged) and `grating_period_offsets_um` (period changed, same fill
  factor) draw extra grating-waveguide-grating structures (`grating_variants_gc.gds`),
  listed with their tooth, trench, period and expected peak shift
  (`layout/grating_variants.csv`).

### Fixed
- **The 3D focusing-grating simulation of a thin film could not be built** ("Fiber_Source is
  outside of the simulation domain"): the fibre source sits at the 2D grating's height (4 µm
  above the core's base with the defaults) but the 3D domain stopped at H + 3.5 µm, below it
  for H < 0.5 µm (e.g. 350 nm at 780 nm). The domain now grows only where the source needs
  it; domains that already held it (e.g. 700 nm at 1550 nm) are unchanged, so their 3D runs
  stay cached.

### Changed
- The model limits in the assumptions table, the report and the benchmark pack say that the
  design stages use vertical walls and point to the sidewall sweep.
- All new settings default to the earlier behaviour and are listed in `config.LEGACY`, so a
  design run with v0.1.2 continues without repeating any stage.

## [0.1.2] - 2026-10-30

A fix found in the first paper run.

### Fixed
- **`--price-only` no longer marks a stage done when it left priced runs out.** A stage with
  both free and priced parts (the checks stage: free tolerance and mode-family checks plus
  priced grating runs; likewise the taper's 3D EME and the FDTD checks of the apodised and
  focusing gratings, when only some of their runs were cached) was recorded as done after a price-only
  run, so the real run that followed said "done earlier with the same settings" and never
  ran the priced part. Such a stage is now kept for the later stages but not marked done:
  the next run does it again and runs what is missing (cloud runs already finished come
  back from the cache, free). The same holds for runs left out by `--spend-cap`, the budget
  or a skip. The console says so after the stage, `state.json` lists them under `not_run`,
  and the GUI shows "priced only: runs again to finish".
- **To repair a design priced with v0.1.0 or v0.1.1:** run it once with `--redo` and the
  first stage whose price-only output said "Price only: not run" (e.g. `--redo checks`);
  the stages after it follow.

## [0.1.1] - 2026-10-29

Work before the paper runs: figures ready for a journal, the grating checks the paper
needs, time and version per stage, and the soliton check with pyLLE.

### Added
- **Grating efficiency against the fibre angle** (checks stage, `[checks] angle_sweep_deg`,
  one small 2D run per angle, priced first): figure `7d_grating_angle`, table
  `tables/grating_angle_sweep.csv` and a report section. Each angle's peak wavelength is set
  beside the first-order grating equation's prediction from the design angle,
  λ = Λ (n_avg ∓ n_top sin θ). Empty by default, so earlier runs keep their settings; both
  examples sweep 8, 10, 14 and 16° around their 12°.
- **Peaks at the end of the simulated band are marked.** A grating whose efficiency peak lies
  at the end of the simulated band has its true peak outside it: its peak efficiency is a
  lower bound. Figures 5b and 5g mark such points (≥ / ≤ and an orange ring), and the grating
  stage prints how many step-A designs peak there and how to widen the band
  (`[grating] bandwidth_um`). Such designs were already not chosen while another peaks
  inside the band.
- **Time and version per stage.** Each stage records its wall time, the TARANG version and
  when it finished (`state.json`); the report's runs section lists them with the credits
  of each stage, so every number in a paper is traced to one version.
- **pyLLE script** (`validation/pylle_soliton/run_pylle.py`):
  - the normalised pump f² and the soliton existence limit ζ_max = π²f²/8, printed before
    anything is solved;
  - the detuning sweep plotted against ζ, the state shown taken from the middle of the
    soliton step;
  - a held single soliton: a sech seed at ζ halfway between √3 and ζ_max, held for 2×10⁴
    round trips, checked to stay a single steady pulse (figure `pylle_single_soliton`);
  - D_int as pyLLE interpolated it against TARANG's, with the modes pyLLE extrapolates
    shaded (figure `pylle_dint`);
  - `pylle_summary.json` with these numbers, and the pulse width against the sech
    approximation √(2ζ) sech(φ √(ζκ/D2)).
  - On the v0.1.0 1550 nm design (208 mW, 4× threshold): f² = 3.63, ζ_max = 4.48; the sweep
    loses its solitons at ζ = 4.52; the single soliton held at ζ = 3.11 stays one pulse
    (16.7 mW in the cavity, 126 fs FWHM; the sech approximation, exact only for ζ ≫ 1, gives
    142 fs); the two D_int agree within 1.4 MHz over 163 GHz.
  - Works with NumPy 2 (pyLLE 4.1 still calls `np.string_`).

- **Literature comparison** (`validation/literature/`): TARANG's D2 against seven
  published Si3N4 microresonators, from the paper's cross-section, cladding, mode, pump and
  FSR only (D2 = −(c/n_g) D1² β2). All seven agree: two measured devices within 5 %
  (Liu et al. 2018 device B, +4.7 %; Liu et al. 2021, +1.1 %), the TE00 and TM00 of a 23 µm
  ring within 20 % of the authors' simulation once the bend is included (Karpov et al. 2018;
  the straight waveguide gets TE00's sign wrong), a Damascene device between the all-air and
  all-SiO2 cross-sections (Liu et al. 2018 device A), and the anomalous TM00 width window of
  an air-clad 430 nm film at 780 nm (Moille et al. 2024). Free, about an hour (local
  mode solver, 70 steps per wavelength).

### Changed
- **Paper-style figures** (`figure_style = "paper"`):
  - panels get letters (a), (b), … in reading order, and the caption in the JSON uses them;
  - titles of up to 6 characters stay on the panel (column headings such as |E|², Ex), and
    `figures.keep_title(ax)` keeps any other;
  - notes written on the figure or beside a panel go to the caption, and a note that spills
    over its panel shrinks (down to 5.5 pt) or goes to the caption;
  - a legend that covers plotted lines, points or bars moves to a free corner, else under
    its panel, clear of the tick labels and the x label; a legend under a panel set in more
    columns than its share of the row takes one column;
  - font sizes by role: ticks 6–7 pt, axis labels 6.5–8 pt, legends 6–7 pt, other text
    6–8 pt;
  - the map dashboard (a mosaic of pictures) is made in the screen style only.
- The bent-mode figure has one legend (straight, bent, their difference) and shorter axis
  labels; the cross-section's mode panel names its colour bar.
- The 780 nm example maps film heights of 300–450 nm (around a 350 nm film) and widths of
  400–900 nm.
- Figures of earlier runs are redrawn once from their saved results (figure version 4).

## [0.1.0] - 2026-10-28

First release. Compared with the pre-release code on `main`, TARANG is now
installable, tested on Linux and Windows, safer with cloud credits, and uses
consistent names inside a single `tarang` package. Old class and parameter names keep
working until v0.2.0; old imports are updated with one command (see
[Upgrading](#upgrading-from-pre-010-code)). The repository stays private until the paper;
the public release and PyPI follow it.

The last part of the work before the release (Phase 15) comes first below: figures for
papers and how exact D is (15A), the simulation figures of a comb paper and TM00 as the
pump mode (15B), and the lab's look, the web page and your measured values (15D). The
sections after it are the earlier work of this release.

Not in this release, planned next: fits of measured transmission scans (Lorentzian and
split resonances, Q histogram, Q_c against the gap, measured D_int, cutback), the grating
spectrum near 1650 nm and the grating efficiency against the fibre angle, and TM00 for the
couplers.

The authors are listed as Divyanshu Tiwari and Esraaj Sarkar Gupta, in this order, in the
README, `CITATION.cff`, the package metadata and the web page.

### Added (15D)

- **Your measured values** (GUI: View → *Your measured values*; `design.toml`: `[measured]`).
  One place for numbers from your own chips and setup, each replacing the assumed one:
  - a ring's **intrinsic Q** (`measured.q_intrinsic`) or a **cutback loss**
    (`measured.propagation_loss_db_cm`) replaces the loss preset in the ring step and in the
    cutback design. A Q holds every loss of the ring, so α = 2π n_g / (λ Q_i) and the straight
    part is α minus the bend loss; the absorption value is kept and the rest counts as
    scattering. Only these two values repeat a step (ring, test waveguides);
  - a **coupler insertion loss** (`measured.coupler_loss_db`) is shown next to the simulated
    loss budget (the simulation is not changed);
  - film and BOX thickness, width and thickness scatter, fibre MFD and angle, n2 and dn/dT
    can be ticked as measured (`measured.keys`);
  - `measured.source` (chip, method, date) is given as the source of every measured value in
    the assumptions table and the report.
  The two loss values cannot both be set; a Q outside 1e3–1e10 or a loss outside 0–100 dB/cm
  is flagged.
- **The lab's look in the GUI** (`tarang/gui/theme.py`): the dark theme of the LOQM software
  pages (background #080b18, violet #7b61ff, Space Grotesk and IBM Plex Mono from Google
  Fonts with system fonts as the fallback offline), the product name in the lab gradient,
  mono section labels and status pills. The launcher passes only the theme options the
  installed Streamlit knows. `python -m tarang.gui --plain` keeps Streamlit's light look
  (projector, print). Figures stay white.
- **The TARANG web page** for the lab site (`docs/web/index.html` with `docs/web/assets/`):
  one static page, no script, in the same style; the design steps, one design walked
  through with its figures and GUI screenshots, platforms and getting started. It goes on
  the site with the public release.

### Fixed (15D)

- The ring stage's summary line printed the bend loss as a number (e.g. 6.6e-05) after the
  bend-loss line had called it below the solver's resolution; it now says `< 0.001`.

### Added (15B)

- **Dispersive waves:** the zeros of D_int(μ) away from the pump (|μ| ≥ 3) are marked on the
  ring's D_int panel, listed in `tables/dispersion_profiles.csv` (`DW_nm`), the ring stage's
  messages and the report.
- **A_eff(λ) and γ(λ)** of TE00 over the band (`gamma_<geometry>.png`; the broadband records
  carry `aeff_TE0_um2`). The tool takes `--n2`, which the design passes from
  `assumptions.n2_m2_w`.
- **Map 10: TE00 and TM00 anomalous regions** on one map, with both zero-dispersion contours
  and the guided TE/TM counts (`maps/map10_TE_TM_anomalous.png`; needs the map's TM data).
- **Resonance shift with temperature** in the ring stage and the report: dλ/dT =
  (λ / n_g) dn_eff/dT, as a range from the core fraction of the mode. New assumptions
  `dn_dT_core_per_K` (2.45e-5) and `dn_dT_box_per_K` (0.95e-5), from Arbabi and Goddard,
  Opt. Lett. 38, 3878 (2013), are shown in the assumptions table.
- **TM00 as the pump mode** (`cross_section.pump_mode = "TM00"`, also in the GUI's
  cross-section step), for any wavelength. The map ranks TM00 targets by the TM00 rule
  (anomalous D_TM0 and one guided TM mode), then by the index distance from TM00 to the
  nearest guided TE mode. TM00 lies between the TE modes of a wide guide and hybridises
  where it crosses one; closer than 0.01 is marked degenerate on the maps. The rule carries through the candidate comparison, the check (finalists,
  bend, mesh band), the ring's broadband dispersion, D_int and γ, the bend loss, the
  bent-mode figure, the LLE inputs and the ring-bus gap. There the 3D FDTD launches and
  records TM00 (`ModeSortSpec` on the TM fraction; TE designs keep their one-mode spec, so
  their simulations and cached results are unchanged). The report, key numbers and tables
  name the mode. The couplers (grating, edge), their checks, the layout and the
  whole-device model are designed for TE00 only so far: a TM00 design stops before them
  with a message saying which steps to run. The tools take `--pump TE00|TM00` (maps,
  report, convergence) and `--pump-mode` (broadband); solver records now also carry
  A_eff, core fraction, loss and second-mode gap of TM00.
- **`validation/pylle_soliton/run_pylle.py`** (outside the package): runs pyLLE on a design's
  `lle/` files and saves the soliton steps, comb spectrum and intracavity pulse with their
  numbers. It checks the inputs without pyLLE (`--dry-run`).

### Added

- **Every figure is saved with its numbers.** Next to each figure, `<name>_data.csv` holds
  every plotted line, point set, bar set, error bar and reference line, one row per point.
  Maps and images go to `<name>_data.npz`. `<name>_meta.json` holds the axis labels, scales,
  limits and series names, the TARANG, Tidy3D, numpy and matplotlib versions, and the
  settings. Turn it off with `run.figure_data = false`. The writer is `tarang.figures`,
  shared by the design run and the dispersion-mapping tools.
- **Paper style** (`run.figure_style = "paper"`): each figure is saved 3.4 in wide for one
  column of panels and 7 in otherwise, into `figures_paper/`. Text (6–8.5 pt), lines and
  markers are scaled to that size. Titles move to the caption in `<name>_meta.json`, since a
  paper puts them in the caption. Dense in-cell numbers of maps are left out, and legends
  under a panel get at most two columns. The screen
  figures stay. A run with `--redo` reads every cloud result from its cache, so it is free
  when no other setting changed.
- **The dispersion-mapping tools** (map, broadband, mesh check, finalist report) now write
  the design's formats (PDF as well as PNG) and the numbers.
- **Mesh band of D.** The mesh check runs `cross_section.mesh_ladder` (default 50, 60, 70,
  80, 90 steps per wavelength). D and n_g are quoted as the median over the ladder ± the
  largest distance of any mesh from it, in the report, the GUI's key numbers and
  `tables/mesh_band.csv`. The convergence figures show that band.

### Changed

- **The mode solver's grid is snapped to the four core edges** (`cross_section.snap_grid`,
  on). Without it, where an edge falls inside a cell changes from mesh to mesh, and D
  zig-zags. For 700 × 1000 nm at 1550 nm the spread over 50–90 steps was ±12 ps/(nm·km)
  (378.7, 373.6, 361.6, 372.5, 374.6); snapped it is ±3 (374.0, 374.0, 376.8, 373.8, 370.9,
  373.7). A design whose cross-section was computed before keeps its numbers: it runs on
  with `snap_grid = false` (said when it starts). To move it to the snapped grid, set
  `snap_grid = true` in its `design.toml`; its cross-section is then mapped again (local,
  free). Records carry `snap`, so snapped and unsnapped results are never mixed.
- The mesh-check figures give the cell size from the core index at the design wavelength.
  It was always taken at 1550 nm before. They no longer mark the old 20-step default.

### Fixed

- **Landscape legends** (grating, apodised, focusing): the key of the simulated points took
  the colour of one point of the colour map. It is now neutral grey.

**Earlier work of this release:**


### Added

- **User guide** ([docs/USER_GUIDE.md](docs/USER_GUIDE.md)): a design in the GUI step by
  step for both paths (ring with grating couplers; test waveguides with edge couplers), what
  each step computes from first principles, what to set and check, credits and Tidy3D jobs,
  the files and the benchmark pack, units and common mistakes; with screenshots.
- **GUI: Exit button** (bottom of the left panel) stops the GUI; a run still going can go on
  without it or be stopped first. **Tidy3D jobs**: every cloud simulation of a step (and of
  the design, left panel) with status, estimate, billed cost, date and a link to it in the
  Tidy3D web interface (from each run's `task.json`; **Find the missing links** asks Tidy3D
  for runs saved before task records). **Empty settings show their value** (greyed in the
  field and written under it: the default worked out from your other settings, or the
  step's recommendation once it has run). The **loss presets** name their paper and total
  loss in the drop-down, with the full source and note below it. Step buttons show the whole
  title (no hover text over them) and a legend of the status icons.
- **Plausible values** (`config.RANGES_UM`, `range_problem`, `implausible`): film, BOX, core
  height and width (and the mapped ones), lensed-fibre spot and fibre MFD must lie in a
  plausible range in µm; a value outside (nearly always nm typed for µm) is refused by the
  GUI with the value meant ("did you mean 0.7 µm (700 nm)?"), shown on every step with Run
  disabled, asked again in the terminal forms, and stops a design run before its first stage
  (`SettingsError`, a message instead of a traceback).
- **Choosing the cross-section from every candidate, after comparing them.** The map's
  choice lists every target geometry (not only the top 8). The candidates you tick (the top
  four by default) are compared side by side before the choice (`cross_section.compare`,
  local, free): each at the check mesh with its tolerance box, TE/TM split and second-mode
  margin, D and loss in a bend (the ring radius for the FSR, or the spiral radius), TE00/TM00
  mode profiles, D over the band and D_int (`figures/2_candidates/`,
  `tables/candidates_*.csv`). The chosen cross-section's finalist report now includes its
  bend (its bend panels were empty).
- **Dispersion-engineering figures and tables with the others.** The map, candidates,
  finalists, mesh convergence and the ring's dispersion profile are written to
  `figures/2_dispersion_map/`, `figures/2_candidates/`, `figures/2_finalists/`,
  `figures/2_mesh_convergence/`, `figures/3_dispersion_profile/`; their tables to
  `tables/`; the raw solver data stays in `results/` (what makes a repeated solve free).
  `--plots-dir` on `dispersion_mapping.maps`, `.broadband` and `.convergence` (the default is
  unchanged). Older designs keep `results/plots_*`; the GUI, report and benchmark pack read
  both.
- **GUI: the dispersion-engineering suite** is shown where it belongs: the cross-section
  step (also while it waits for your choice) shows the design map, the decision dashboard,
  the nine maps (D, TE/TM splitting, second-mode margin, sensitivity to width and to
  thickness, robust window, group index, γ, confinement), D and the guided modes against
  width and height, the mesh convergence, the finalists and the table of target geometries;
  the ring step its dispersion profile. They were saved under `results/` but not shown. The
  All results Figures and Tables tabs and the zip download include them (not the raw solver
  data).
- **Benchmark pack:** `comparison.csv` (every number of `results.csv` with empty columns for
  another solver's value, its settings, the difference and notes, to fill in and send back),
  and the TARANG, Tidy3D, NumPy and Python versions in its README.
- **Guided design in the GUI** (the default view of `python -m tarang.gui`): the steps of the
  design one at a time. Step 1 asks the two choices (ring for combs or test waveguides;
  grating or edge couplers; which gratings, or the lensed fibre's spot) with drawings of
  each option; every later step shows a drawing of what it designs, its settings as a form,
  Run (cloud steps priced first, then run with that spend cap), and once run what it
  recommends and why (one click writes the recommended values where they are settings), its
  key numbers and figures. The cross-section map stops for your choice of candidate. The
  layout step shows `design.gds` as it goes to the mask; the last step offers the report as
  one HTML page with its figures (print it to PDF), everything as a zip and the benchmark
  pack. `tarang.gui.wizard` holds the steps and their logic without Streamlit;
  `tarang.gui.illustrations` the drawings. The earlier view stays as "All results".
- **Edge coupling** (`run.coupling = "edge"`, asked with the goal; `[edge]` settings): a wide
  facet for a lensed fibre, the right choice for an air-clad film. New stage `edge` (after
  the focusing grating): the facet's TE00 (local solve with the BOX and the Si handle)
  against the fibre spot (MFD ± tolerance) over facet width and fibre height, as butt
  coupling (mode overlap x Fresnel transmission, free; figure 12a); taper loss against
  length for linear, parabolic (w² linear) and power-law shapes (converged 2D model, free;
  one Tidy3D EME per shape, priced; figure 12b), the length being the shortest from which
  the loss stays below half the accepted loss; one small 3D FDTD of the facet (priced): the
  waveguide runs through the absorbing boundary, the field 0.5 µm past the facet gives the
  coupling for any fibre offset (y, z), spot size and working distance by reciprocity, and
  the backward mode amplitude the facet reflection (figure 12c). On the mask the waveguides
  run facet to facet across the chip (`edge.chip_length_um`), with the taper, a straight at
  the facet width and an overhang into the dicing lane; the chip outline and the lanes are
  drawn on their own layers (not etched), devices at least `edge.pitch_um` apart
  (`layout/chip.json`); cutback spirals have the requested facet-to-facet length. The
  whole-device model treats the chip as a Fabry-Perot cavity between the two facets; the
  loss budget, the report (section 5), the benchmark pack and the GUI summary include it.
- Taper shapes (`taper.profile_width`, used by the edge stage): linear, parabolic and power
  law, in the 2D model and the EME; the 2D model can average the permittivity of the grid
  cell at the wall (`smooth`), so the width changes continuously (without it, long tapers
  show a spurious loss from width steps of two grid cells).
- **Design goal** (`run.goal`, asked first): `comb_ring` (as before) or `loss_test`, test
  waveguides for propagation loss. Stages of the other goal are left out (the ring and gap
  for `loss_test`; their settings do not affect the other stages' saved results). With
  `loss_test` and a given cross-section the map is skipped; otherwise the map ranks
  single-mode cross-sections.
- **Test-waveguide stage** (`waveguides`, local, free): bend loss against radius (local
  bent-mode solve) and the smallest spiral radius (bend loss below a tenth of the expected
  loss); the precision of the cutback fit, σ_α = σ / √Σ(L − L̄)² with σ the coupling scatter
  per structure, and the lengths that reach `waveguides.target_precision` (for 0.4 dB/cm and
  0.3 dB scatter: 0, 3, 5.5 and 10.5 cm for ±10 %); figure 3w. The whole-device stage then
  gives the expected cutback line and every structure's spectrum with its Fabry-Perot
  ripple (figure 11a, `tables/device_cutback.csv`).
- **Cutback spirals in the GDS**: double Archimedean spirals (two interleaved arms, a centre
  S-bend at the smallest radius, leads to the couplers), each of exactly the requested
  length (`layout/spirals.csv`), with the couplers at both ends.
- **Reference waveguide beside every ring**: `waveguide_gc.gds` (the same couplers without a
  ring) is now drawn for ring designs too (`layout.reference`); measuring it gives the
  coupler loss. Before, it was drawn only when no gap had been designed.
- **Couplers on the mask** (`layout.coupler`): `auto` (as before), `uniform`, `apodised`,
  `focusing`, or `all` (uniform `*_gc`, apodised `*_agc` and focusing `*_fgc` side by side);
  the loss budget and the whole-device model follow the main coupler.
- **Gap variants** (`layout.gap_offsets_um`): extra rings with the gap moved by these amounts.
- **Back-reflection of the kept apodised grating** (`apodise.reflection_check`, one small 2D
  reverse run, priced first); the whole-device ripple uses the reflection of the grating
  actually drawn.
- **Recommendations** in each stage's results (`recommend`: the options, the recommended one
  and why), for the GUI. `cross_section.stop_after_map` stops after the map so a candidate
  can be chosen, then the stage is run again.

- **Design GUI** (`python -m tarang.gui`, extra `[gui]`: Streamlit). In the browser, on your
  own computer: pick or create a design (defaults or an example file), see the FlexCredits
  spent and left and the Tidy3D balance, change the two credit limits (checked like the
  run's own limit table), choose stages, **Estimate cost** (runs nothing that costs),
  **Run** (in the background, `--yes` with a spend cap) and **Stop** (like Ctrl+C, work done
  is kept), with the run's output live. Tabs: summary, whole device, figures, tables (with
  download), the report with its figures, every file with its path, `design.toml` (checked
  before saving) and the full log. `tarang.gui.data` holds the data layer without Streamlit.
- **Whole-device stage** (`--only device`, free, on by default; `[device]` settings). A
  circuit model joins each part's 2 x 2 scattering matrix (Redheffer star product): coupler
  spectrum (uniform or apodised 2D grating x lateral overlap x taper, or the focusing
  grating's 3D FDTD / model x tip taper), the bus with its loss, the ring as an all-pass
  filter whose resonances are the dispersion solve's mode frequencies (so *D*<sub>int</sub> is
  included) with κ²(λ) from the gap/checks FDTD, and the gratings' back-reflection from the
  checks stage (Fabry-Perot ripple). Gives the fibre-to-fibre spectrum over the band, a
  close-up at the pump and every resonance's Q<sub>i</sub>, Q<sub>c</sub>, Q<sub>L</sub>, K,
  linewidth and dip for the critical and over-coupled gaps (figures 11a, 11b;
  `tables/device_resonances.csv`, `device_spectrum.csv`, `device_envelope.csv`; report
  section 7e; benchmark pack).
- **Credit limits at the start of every run**: one table with the design's total limit and
  the largest single cloud run, beside the Tidy3D balance and expiry; neither can be set
  above what the account holds (the per-stage limit rows are gone). `--price-only` goes
  through the stages and lists every cloud estimate with a total, running nothing that
  costs (cached, free steps still run); `--spend-cap FC` limits what one session may spend.
- **Apodisation preference and a second recipe.** `apodise.prefer = "efficiency"` (default)
  keeps the apodised grating when it is more efficient at the design wavelength;
  `"bandwidth"` when its 1 dB band is wider and it is at most 0.5 dB below the uniform
  grating there. `apodise.ramp_check = true` also tries the linear fill-factor ramp of
  Marchetti et al. (*Sci. Rep.* **7**, 16670 (2017)) from the weakest usable tooth, five ramp
  rates x three fibre positions in 2D FDTD (priced; figure 9d, `tables/apodised_ramp.csv`),
  and keeps whichever design the preference favours. The kept design's spectrum is saved
  (`tables/apodised_spectrum.csv`; rerunning the stage reads it from the cache, free).
- `focus.mesh_steps` (default 12) for the focusing grating's 3D check; its spectrum is
  saved (`tables/focusing_spectrum_3d.csv`).
- **Example design files** `examples/design_sin1550.toml` and `examples/design_sin780.toml`
  (700 nm Si3N4 / mapped film, 4 µm BOX, air top, full-etch gratings, 200 nm narrowest
  trench, apodised and focusing gratings on).

- **Taper stage** (`--only taper`). The grating width that best matches the fibre: the
  lateral overlap η_y of the fibre's Gaussian with the grating's fundamental lateral mode
  (effective-index method; free), so the 3D efficiency is about η_2D·η_y (for the 1550 nm
  design the optimum is about 14.5 µm, η_y 99 % against 97 % at 12 µm). The taper length:
  a free 2D model of the linear taper (effective-index method, 600 graded cells joined by
  mode overlaps, converged) and one Tidy3D EME run (even modes, 120 graded cells x 20
  modes, EMELengthSweep) give the fundamental-mode transmission against length; the
  shortest taper below `taper.max_loss_db` is chosen from the 3D EME when its loss does not
  rise with length (converged), otherwise from the 2D model (about 270 µm for 14.5 → 1 µm
  at 0.05 dB). The 2D model also predicts the staircase error of the 3D cell count before
  the run is priced. The layout and the fibre-to-fibre loss budget use both
  (`taper.use_in_layout`). (In the first version 30 equal cells and 8 modes made the 3D loss
  jump between 0.2 and 1.1 dB with length; the 2D model reproduces that with the same cells.)
- **Apodised grating stage** (`--only apodise`; opt-in with `apodise.run = true`, so a first
  design run uses the uniform grating only and pays nothing here). The scattering strength α and the
  phase-matched period of each fill factor are measured on uniform gratings (small 2D
  runs: TE0 launched from the waveguide, field 1.5 µm above the grating; the decay of |E|²
  gives α, its phase slope the Bloch index). The tooth list follows
  α(x) = A·G²/(2(1 − A∫G²)) so the emitted light has the fibre's Gaussian shape; a 1D
  emission model (uniform grating: the textbook 80 % ceiling) predicts the gain before the
  2D FDTD check is priced. α and n_B are fitted to the complex field above the grating as
  a forward wave decaying from the start plus a backward wave decaying from the end (the
  light reflected at the grating's end, which also scatters up and makes |E|² fringe), each
  with its near-field harmonics; on the 1550 nm design this explains the field to within
  2-13 % for fill factors 0.65-0.908 (a single exponential fit had read 0.094/µm at FF 0.65
  and zero above FF 0.85). Only one monotonic branch of fill factors is used (α falling and
  the Bloch index rising with fill factor, from the strongest scatterer up); points are
  rejected when the decay is too weak to measure, the fits are poor, or the second
  diffraction order also radiates up (its field above the grating spoils the phase). The
  2D check runs in two rounds: the period scale that puts the peak on the design wavelength
  (5 runs), then that scale at three fibre positions (3 runs). Every tooth is etched through
  the film (one full etch, as for the rest of the chip); `apodise.min_trench_um` sets the
  narrowest trench the etch clears (narrow trenches etch more slowly in ICP-RIE), which
  limits how weakly a tooth can scatter. Fill factors with narrower trenches are neither run
  nor used, and the report lists the trench widths of the design. When the apodised grating beats the uniform one, the layout uses
  it (`layout/grating_teeth.csv`, and the teeth as a matrix in `parameters.m`).
  `GratingConfig(teeth=...)` builds a grating from an explicit tooth list.
- **Focusing grating stage** (`--only focus`; opt-in with `focus.run = true`). The teeth of
  the straight grating (uniform, or apodised when it was checked and is better) are curved
  into confocal ellipses n_B r − n_top sin θ · r cos φ = Φ around the waveguide tip, so the
  light scattered into the film converges onto the tip and a few-µm slab replaces the long
  taper (for the 1550 nm design about 45 µm instead of about 320 µm from the waveguide to
  the grating's end). The in-plane focusing is computed for free from the angular spectrum
  of the fibre spot on the arc against the tip's mode (effective-index method) over the
  tip-to-grating distance and the tip width (a wider tip, with a short taper from the 2D
  taper model, allows a narrower light cone; `focus.max_half_angle_deg` keeps the cone
  where the model holds). The layout draws the tip taper, the sector and the curved teeth
  in extra `*_fgc` cells beside the straight-grating `*_gc` cells (both in `design.gds`, so
  one mask can carry both; `tables/focusing_teeth.csv`); with `focus.use_in_layout` the
  focusing grating is the main coupler and the loss budget uses the focusing efficiency
  instead of the lateral overlap and the long taper. A 3D FDTD of the whole focusing
  coupler is optional (`focus.check_3d`, priced first).
- **Efficiency landscapes** (contour maps over two design parameters, from runs already
  made; every simulated point drawn, the chosen design as a red X): uniform grating, period ×
  fill factor (5g; older runs get it from their sweep table); apodised grating, fibre
  position × period scale (9c); focusing grating, tip-to-grating distance × tip width (10a).
- **Reflections.** The arc-end reflection of the partial ring and the bus reflection are
  read from the saved gap runs (free; checks stage, report). The reverse grating run is a
  closed box: a plane behind the source adds the light scattered backwards.
- **A picture of every cloud run's geometry** in `figures/sims/`, named like its cloud
  folder; `--runs` draws them for earlier runs too. Batch links name their case
  (e.g. `angle 11° (gc2D_...)`), so runs with the same name can be told apart.
- `inner_box_recess_um` for the full- and half-ring builders as well (0.1 keeps the old
  geometry bit for bit; 0 gives a flat BOX).
- EME simulations go through the same verified cache as FDTD runs, and `--runs` draws their
  pictures too.

- **Every cloud run has a web link and survives Ctrl+C.** Each run writes `task.json`
  (Tidy3D task id, a link that opens the simulation in the Tidy3D web interface, status,
  estimated and billed cost, date) next to its results; links are printed as runs start and
  listed in `tables/cloud_runs.csv` and the report. A run interrupted while it was running
  on Tidy3D is picked up again on the next start instead of being submitted (and paid)
  twice; a run that failed on Tidy3D is submitted again. Batch runs do the same per task.
  `python -m tarang.design --runs` lists every run and finds the links of runs made before
  these records.
- **Credits commands.** `--credits` (limit, spent, what it was spent on by stage and date,
  account balance and expiry), `--budget FC` (this design's limit), `--reset-spent` (start
  the count at 0; the history is kept). Every cost is now recorded with its stage and date.
- **One table per stage.** Each stage shows its settings in one table: Enter accepts, a row
  number changes that value, `?` explains, `q` stops. Saved settings are listed, not asked
  again; `--review` asks anyway.
- **Checks stage** (`--only checks`; free parts are local or from saved results, cloud
  parts priced first):
  gap tolerance (coupling ratio K, loaded Q and resonance depth with the waveguides ± the
  width tolerance); an independent check of the gap by coupled-mode theory (even/odd
  supermodes, κ = πΔn/λ, θ = κ√(2πR/γ): 466 nm against 470 nm from 3D FDTD for the 1550 nm
  design); FSR over the tolerance box; guided mode families of the bent ring waveguide and
  how often they cross TE00; fibre-to-fibre loss budget; optional coupling across the band
  (both gaps, 3D FDTD recorded at `gap.band_points` wavelengths); grating tolerances (fibre
  angle ± `checks.angle_tolerance_deg`, film thickness, tooth width ±
  `checks.litho_bias_um`, 1.5× finer mesh) and a reverse run giving the power up, into the
  substrate and past the grating, the back-reflection and the directionality; optional
  gap mesh check.
- **Figures for publication.** Every figure is written as 300 dpi PNG and PDF (fonts
  embedded; `run.figure_formats` adds SVG, `run.figure_dpi` sets the resolution) in a
  colour-blind-safe palette. New: TE00/TM00 mode profiles with |E| and each component,
  straight against bent mode, gap coupling on linear and log scales with the fit, coupler
  supermodes, a top-view field map of the gap run nearest the critical gap, coupling against
  wavelength, grating checks and the loss budget. A figure held open by another program is
  saved beside it as `<name>_new.png` instead of failing.
- **Inputs for a comb (LLE) solver.** The layout stage writes `lle/lle_inputs.json` (pump,
  FSR, D2, D3, Q_i, Q_c, Q_L, loss rates, threshold, γ = 2πn₂/(λA_eff), with units and
  definitions), `lle/pyLLE_dispersion.csv` (mode number, resonance frequency: pyLLE's
  dispersion-file format) and `lle/integrated_dispersion.csv`.
- `gap.ring_inner_box_recess_um`: how far the air inside the ring reaches into the BOX in
  the gap simulation (0 for new designs: a flat BOX, as fabricated; earlier designs keep
  0.1 µm so their results stay valid). `gap.band_points`: wavelengths recorded at the ring
  ports.
- The report and `benchmark_pack/` gain the checks, the coupled-mode check, the LLE inputs,
  the cloud runs with links, the spending by stage and the software versions; the pack
  includes the PDF figures and `lle/`.

- **Design runs show and record everything.** Before each stage the tool draws what it is
  about to simulate (stack and TE00 mode, partial ring and bus, grating with the fibre
  beam), before any cost question; every cloud run prints a progress line; each stage saves
  its figures (gap coupling against gap; grating period × fill-factor map, fill-factor /
  period / fibre-position sensitivity, spectrum, field; layout views). The run starts with
  the table of assumed values (losses, *n*<sub>2</sub>, fibre MFD, tolerances) and their
  published sources (`ring.loss_preset`: `typical_ebl`, `annealed_low_loss`,
  `state_of_the_art`); your own values replace them. The report shows every figure and a
  threshold estimate, and `benchmark_pack/` (plus a zip) holds a step-by-step README for
  repeating the design in another solver, `assumptions.csv`, `results.csv`, the n, k data
  used, figures, tables, simulation files and the GDS.
- Grating couplers: `GratingConfig.fiber_tilt` (`"towards"` or `"away"` the waveguide) and
  `bandwidth_um` (half-width of the recorded spectrum, default 0.1 µm);
  `GratingCoupler.get_spectrum()` / `get_spectrum_summary()` (peak, value at the design
  wavelength, 1 dB / 3 dB bandwidths); `phase_matched_period()` and `spectrum_summary()`.
- Design tool grating stage in three steps: a period × fill-factor map around each fill
  factor's phase-matched period (all runs submitted together), the period moved so the
  efficiency peak lands on the design wavelength with fill factor and period varied around
  it, then the fibre position. Designs below `grating.min_feature_um` are not simulated;
  a best design at the edge of a swept range is reported.
- `ring_gap_sweep(reference=...)`: `"ring_port"` reads the power entering the ring arc,
  `"bus_only"` divides the through power by that of the bus alone (one extra run);
  `bus_only_device()`.
- `tarang.utilities.cloud_run.progress_listener()` (events for every cloud run) and
  `account_status()` (FlexCredit balance and expiry); the design tool stops before a cloud
  stage when the credits have expired or are short.

- **Guided design** (`python -m tarang.design`): materials → cross-section → ring →
  ring–bus gap → grating coupler → layout → report in one session, at any wavelength the
  material data cover. Each stage asks only what it needs, shows its results, and prices
  cloud stages before asking to run them; answers are saved to `design.toml` so a design
  can be repeated or resumed with `--config ... --yes`. Exports GDS files of the
  waveguide, ring + bus and ring + bus + grating couplers (`gdstk`, new `layout` extra),
  the dimensions as JSON, MATLAB and CSV, and solver-neutral tables of materials and
  key values for checking the design elsewhere.
- `get_medium` accepts the path of your own CSV (`wl`, `n`, optional `k`), e.g. ellipsometry
  of your film, without editing `media.json`; it is fitted and cached like the built-in
  materials.
- Dispersion mapping: `broadband --pump` (pump wavelength for *D*<sub>int</sub>), and
  `--box` / `--cladding-height` for `broadband` and `convergence`, as `sweep` already had.
- **Dispersion mapping** (`tarang.waveguide.dispersion_mapping`): command-line tools for robust
  height × width dispersion sweeps, maps, mesh-convergence studies, broadband *D*(λ) and
  integrated dispersion, and finalist reports against a baseline. Local mode solver
  only, no FlexCredits; results are appended line by line, so interrupted sweeps resume.
- **Verified result cache** (`tarang/utilities/cloud_run.py`): every cloud result is stored
  under a SHA-256 fingerprint of the complete simulation (geometry, materials, mesh,
  sources, monitors), with `simulation.json` saved next to `raw_simulation_data.hdf5`.
  Each cache hit is checked against the stored simulation.
- **Cost guard**: each job is priced before it starts and stopped if it exceeds
  `max_cost` (per device or sweep) or `$TARANG_MAX_COST`; `CostLimitExceededError` is
  raised and nothing is charged.
- **Nested sampling on every OS**: dynesty backend next to MultiNest
  (`tarang/utilities/nested_backends.py`); `backend="auto"` picks MultiNest when its library
  loads and dynesty otherwise. Both write MultiNest-format chains. Seeded dynesty runs
  resume by replaying cached evaluations.
- **Installable package**: `pyproject.toml` (distribution `tarang-photonics`) with extras
  `[plots]`, `[notebooks]`, `[multinest]`, `[test]`; cross-platform `environment.yml`.
- **Material `si_franta`**: float-zone crystalline silicon (Franta 2017, 0.03–310 µm),
  for silicon at 1550 nm, where the `si` dataset has no data.
- **Documentation**: a rewritten README (contents table, where-to-start diagram, quick
  start with the figures it produces, cost control, troubleshooting), this changelog, `CONTRIBUTING.md`, `CITATION.cff`,
  `tarang/media/data/SOURCES.md` (reference, sample and range of every material dataset), and
  material fit-versus-data figures (`docs/make_material_figures.py`).
- **Example notebooks** `dispersion_mapping_example.ipynb` (choosing core height and
  width: design map, mesh convergence, tolerance report, integrated dispersion; local) and
  `cloud_basics_example.ipynb` (fingerprints, cache, cost limits). The other notebooks
  open with a table of the functions they show, set a cost cap for their cloud cells, and
  now also cover `get_dispersion_vs_wavelength`, the guided-mode check, the FDTD radius
  sweep and the critical-coupling gap sweep.
- **Tests and CI**: 200+ tests (fake cloud, no FlexCredits) run on every pull request on
  Ubuntu and Windows with Python 3.11 and 3.12, plus a MultiNest job, a job that builds
  and installs the package, a conda-environment check, and an optional real-cloud smoke
  test started by hand.
- `tarang.set_tidy3d_log_level()`; `RidgeWaveguide.get_modes(require_guided=True)`;
  `MonitorDataError` explains whether a monitor is undefined or has no data.

### Changed

- **Figures.** 3b bent mode with a cut and the bent − straight difference (the 4 nm shift
  is visible); 4d field map zoom kept inside the data, with the standing-wave stripes
  explained; 5b grating map: the best point outlined, the final design starred, readable
  labels; 5d: the 1 dB and 3 dB lines labelled; 7a: a smooth fit of κ²(λ), the K = 1
  wavelengths marked, the resonance depth drawn from the fit (the sampled points made the
  peaks look finite); 7b: distinct line styles. Runs made before keep their results and get
  the new figures, free, when their report is next written.
- The report ends with "Known limits"; the loss budget includes the taper and the lateral
  overlap once the taper stage has run.

- **Grating couplers are fed "towards" the waveguide by default.** Before, any `theta_deg`
  was made negative, which always gave a beam travelling away from the waveguide
  (period λ / (n_eff + sin θ)); the usual two-fibre setup (fibres on two holders forming a
  V over mirrored couplers) needs λ / (n_eff − sin θ). `theta_deg` is now the angle from
  vertical (its sign is ignored) and `fiber_tilt="away"` gives the old orientation.
  `source_x` is now the beam centre on the grating surface (it was the centre at the
  source plane, 3 µm higher), and the mode monitor records ±100 nm instead of ±10 nm.
  Grating simulations therefore change, and earlier cached grating results are not reused.
  The example notebooks and `nested_sampling_example.py` use the "towards" equivalent of
  their earlier design (period 1.052 µm instead of 0.820 µm).
- Design tool: the ring–bus gap stage measures the coupled power where light enters the
  ring (`gap.reference = "ring_port"`), grating defaults are 30 teeth, fill factors
  0.5–0.9 (full etch) and five fibre positions, and cross-section candidates with the same
  robustness are ordered by the TE00/TM00 index split instead of a second-mode margin that
  measured a radiation mode.

- Dispersion-mapping figures and the finalist report name the core material in use instead
  of assuming Si₃N₄ (Luke) data.
- **One package.** All code moved into the `tarang` package (`tarang.media`,
  `tarang.geometries`, `tarang.waveguide`, `tarang.ring_resonator`,
  `tarang.grating_coupler`, `tarang.edge_coupler`, `tarang.utilities`), so installing
  TARANG adds a single name to an environment instead of eight generic ones. The example
  notebooks and `nested_sampling_example.py` moved to `examples/`. The dispersion-mapping
  tools are now `python -m tarang.waveguide.dispersion_mapping.<tool>`.
- **Names** follow one convention (PEP 8): packages `grating_coupler`, `edge_coupler`,
  `ring_resonator`; classes in CapWords; one parameter name per physical layer
  (`box_*`, `handle_*`, `top_cladding_*`) and `wavelength_um` everywhere. Old class and
  parameter names are deprecated aliases (table below).
- **`sio2` now means bulk fused silica** (Malitson 1965, n = 1.444 at 1550 nm). It
  previously pointed to a silica-microsphere dataset (n = 1.420), which remains available
  as `sio2_nyakuchena`. Simulations with `sio2` therefore change (and run again).
- Mode sources and monitors target the core material's index instead of a fixed 2.0, so
  the fundamental mode is found for any core material.
- `RidgeWaveguide.get_dispersion()` identifies TE00 at every wavelength (previously the
  mode index from the centre wavelength was reused, which corrupted *D* where TE and TM
  cross) and derives *D* and *n*<sub>g</sub> from a polynomial fit of *n*<sub>eff</sub>(λ).
  New keys: `group_index`, `guided_te_count`, `guided_tm_count`, `n_cutoff`.
- `is_singlemode` now means exactly one guided TE mode, counting guided modes per
  polarization against the higher of the box and top-cladding indices (previously mode
  index 2 was compared with the substrate index only).
- The three waveguide sweeps default to 50 mesh steps per wavelength (20 gave *D* about
  25 % low) and accept `top_cladding_medium` / `top_cladding_height`. Device geometry
  defaults, and therefore FDTD costs, are unchanged.

### Fixed

- GUI: the Materials step showed the figures of the focusing grating, the whole device and
  the edge coupler too (its figure filter `^1` also matched `10a_`, `11a_`, `12a_`).

- Whole-device spectrum: beyond the first and last computed resonance (half an FSR at each
  end of the band) the ring's phase was held at the end resonance, so the trace sat on a dip
  there (e.g. −21.6 dB at 1450 nm); it now continues with the local FSR.
- Edge coupler: the headline coupling is the spectrum at the design wavelength; the
  alignment and spot-size maps are at the recorded wavelength nearest to it (now said so;
  before, that wavelength's value was reported as the design wavelength's).

- Whole-device model and loss budget with the focusing grating's 3D FDTD: the 3D run already
  contains the tip taper, which was counted a second time (0.02 dB per coupler); the loss
  budget now uses the 3D result (it used the 2D grating with the in-plane model, so the
  budget and the device model differed by about 0.5 dB).
- Coupler spectra are interpolated in log(η) between the simulated wavelengths (a linear
  interpolation drew V-shaped notches in dB far from the peak); the device figures show the
  single coupler's simulated points.
- Layout figure with gap variants: it showed the first variant in the file (e.g. gap 381 nm)
  while labelling the critical gap; it now shows the critical ring.
- The report of a test-waveguide design no longer lists the ring's checks (gap tolerance,
  FSR, mode families, coupling across the band) or the ring's known limits; the summary
  table shows the coupler actually on the mask, the fibre-to-fibre transmission and the
  cutback precision.
- Bend losses below the solver's resolution are printed as "< 0.001" (the csv keeps the
  numbers).

- **Bend loss in tight bends** (ring stage, test waveguides): the solver's highest-index
  TE-like solution in a tight bend is a whispering-gallery mode of the substrate, not the
  waveguide mode, and was reported as the bend loss (about 9000 dB/cm at R = 15 µm for a
  700 × 1000 nm guide). The bent TE00 is now picked by its overlap with the straight one,
  in a domain that reaches past the radiation caustic; losses below 0.001 dB/cm are
  reported as below the solver's resolution. Rings of the existing 1550 nm design
  (R = 107.5 µm) were not affected.

- Stopping a design run (q, Ctrl+C, the GUI's Stop) while the local mode solver maps the
  cross-section left the solver's worker processes running until every queued point was
  done; they now stop with it (finished points are kept and skipped next time).
- The benchmark pack could not describe the taper's EME simulation (`'EMESimulation' object
  has no attribute 'run_time'`); it now lists its cells and the length sweep.

- Runs made with another Tidy3D account are reported as such (their links cannot be found
  with the current API key) instead of suggesting `--runs` would find them.
- `--budget`, `--credits` and the other credit commands given only `--out` now use that
  design's saved settings (before, `--budget` with `--out` alone wrote default settings
  into its `design.toml`).
- Reading the Tidy3D account (credits, expiry) gives up after 15 s when offline instead of
  waiting for Tidy3D's retries.
- The coupled-mode check solves the even and odd supermodes separately with the mirror
  symmetry imposed and the fine mesh covering both cores. Without that, the solver could
  return modes localised in one core each (on Windows already at 0.4-0.6 µm gaps), and
  the check gave a critical gap of 5.6 µm.
- Settings added in this release do not repeat finished stages: a design whose gap ran
  before keeps the values its results were computed with (the session says so), and its
  stage fingerprints are unchanged.

- **Ring–bus critical gap too wide.** The gap sweep took the coupled power as 1 − T with T
  relative to the source, and the simulated bus loses about 0.2 % of the power whatever
  the gap (normalisation and boundaries), which near critical coupling is a third of the
  coupled power. For the 1550 nm design (R = 107.5 µm, 0.4 dB/cm) this gave 532 nm instead
  of 470 nm (over-coupled 464 nm instead of 431 nm), and the fit used only four gaps. The
  power entering the ring and the bus-only reference agree to about 1 %.
- Design tool: settings files that start with a byte-order mark (Windows PowerShell 5)
  are read; the grating stage no longer prints a phase-matched period for the wrong
  orientation.
- Design tool report: building the benchmark pack stopped with "The truth value of an
  array ... is ambiguous" when describing the grating simulation (Tidy3D stores monitor
  frequencies as an array). The grating stage now varies the period again (step B2) when
  step B picks a fill factor other than its centre one, so the final fill factor's period
  is optimised too; the sensitivity figure names what each panel's runs held fixed; a
  gap run loaded twice (data, then field map) is counted once in the progress lines.
- Design tool, second 1550 nm run: the benchmark pack stopped again ("cannot access local
  variable 'np'") on the ring simulation, because numpy was imported only inside the
  Gaussian-beam branch; a simulation that cannot be described is now noted in the README
  instead of stopping the report. **The grating's efficiency peak is put at the design
  wavelength** (`grating.centre_peak`, default true): after steps B/B2, step D moves the
  period (secant steps on the peak wavelength, usually one or two runs) until the peak
  is within 1 nm of it; before, the design with the highest efficiency at the wavelength
  was kept, which can sit on the flank of a peak 8 nm away. `spectrum_summary` finds the
  peak between samples (parabola) and gives the 1 dB / 3 dB band edges; the spectrum
  figure shades the 1 dB band. The layout figure draws every shape with an outline, so
  the 1 µm bus is visible beside the 1 mm device, labels the parts, and adds a zoom of
  the waveguide-to-taper joint.

- **Material fits that swing between sparse data points.** A pole fit can pass through
  every tabulated point and still oscillate between them: `si3n4` fitted over 0.68–0.88 µm
  (three data points) gave n = 3.8 and 1.5 between the points instead of 2.03. Every fit,
  new or cached, is now checked against the data between the points; one that strays more
  than 0.002 (or 5 × the requested tolerance) is refitted with fewer poles and, if needed,
  over a wider stretch of the data, with a warning. Fits that pass, including all the
  1550 nm fits of `si3n4`, `sio2` and `si_franta`, are unchanged, and so are fingerprints.
- **Dispersion mapping away from 1550 nm.** The tools always fitted the materials over
  1.1–2.4 µm and computed *D*<sub>int</sub> around a 1550 nm pump, so a 780 nm map used
  extrapolated indices. Materials are now fitted over a range that covers the solved band
  and the pump lies in the band. Telecom results are unchanged (same fit, same fingerprints);
  at 780 nm the change for `si3n4` was 0.03 ps/(nm·km), larger for narrower datasets.
- **Full-etch grating couplers** (`etch_depth = core_height`) no longer contain a
  zero-thickness floor structure; an etch deeper than the film is refused.
- **Result cache missed results run in the session that fitted the materials.** A fresh
  fit returned the fitter's own object, whose index differed from the saved copy in the
  last digit. The mode solver's `target_neff` comes from that index, so a simulation built
  in the fitting session had a different fingerprint from the same simulation in any later
  session, and a cloud result run then was not found again. `get_medium` now returns the
  saved copy in both cases. Results run in later sessions are unaffected.
- Example notebooks: the waveguide and grating-coupler notebooks fitted their materials
  over 0.6–1.2 µm but simulated at 1.55 µm. (For these smooth materials the extrapolated
  index happened to agree to four decimals, so earlier results stand.) They now fit over
  1.35–1.75 µm; the grating coupler uses `si_franta` for silicon; the 1550 nm waveguide
  uses a converged mesh; the nested-sampling cells read the folder
  `nested_sampling_example.py` writes and do not fail before it has run. The notebooks are
  stored without outputs, which also removed about 10 MB of stale results and local paths.

- Grating-coupler results were cached by geometry only, so changing a material reused
  results computed with the old one. All devices are now keyed on the full simulation.
- The nested sampler uploaded every design twice (once only to price it).
- Downloads are written to a temporary file and renamed when complete, so an interrupted
  download is never mistaken for a result.
- `get_medium` warns when `wl_range` extends beyond the data, instead of extrapolating
  silently.
- Stacked refractiveindex.info CSVs are read in memory; source data files are never
  modified.
- Tidy3D API key: Tidy3D reads `SIMCLOUD_APIKEY` or the `tidy3d configure` file, not
  `TIDY3D_API_KEY` as earlier documentation said. TARANG passes the old variable on with a
  warning.
- Command-line tools no longer crash on Windows consoles that cannot print λ or α.
- `import pymultinest` without its native library no longer ends the Python process.
- Notebook calls to settings removed in Tidy3D 2.12.

### Security

Found by an audit before the release (bandit on the code, pip-audit on the installed
dependencies) and fixed:

- **A `design.toml` value of the wrong kind** (a word where a number belongs, `2.5` for a
  number of workers, a single value for a list) is refused when the file is read, naming the
  setting and what it expects (`SettingsError`, exit code 2), instead of failing later inside
  a stage. Whole numbers given as `3.0` and integers given for lengths are taken. Unknown
  settings and sections are a `SettingsError` too (still a `ValueError`). The GUI shows the
  message with the file to correct instead of a traceback.
- **The HTML report** (GUI, Report tab) embeds only pictures inside the design's folder: a
  hand-edited `report.md` cannot pull another file of the computer into the page.
- **A run started from the GUI is no longer shown as running forever** when its process
  number has been reused by another program (after a restart of the computer): the
  process's start time must match the job's.
- **`pillow>=13`** (used by matplotlib and streamlit; 13.0 fixes known vulnerabilities in
  12.x).
- **pip-audit in CI**: the packaging job audits exactly what `pip install` installed and
  warns on the run's page (it does not block a merge). Known and accepted: `filelock` < 4 is
  pinned by tidy3d.
- The MD5 hashes that shorten simulation and cache file names are marked
  `usedforsecurity=False` (same names as before; they never were a security measure).

### Fixed (wrap-up)

- **A map or mesh check no longer stops when a worker process is killed** (nearly always by
  the system, for lack of memory: a 780 nm map point needs about 1.5 GB per worker). The
  finished points are saved as before; the tool says what happened and finishes the
  remaining points with one worker instead of ending with a `BrokenProcessPool` traceback.
  The help of `run.workers` and `--workers` now says about 1.5 GB per worker.

### Changed (wrap-up)

- **Choice panel**: while a comparison or the check runs, it says which ("Comparing 3
  candidates", "Checking 0.7 × 1 µm") and since when; the buttons are greyed until it
  finishes (15 to 20 min per cross-section on a laptop).

### Deprecated

The old class, parameter and attribute names in the table below work in v0.1.0 with a
`DeprecationWarning` naming the replacement, and will be **removed in v0.2.0**.

### Removed

- `requirements-test.txt` (replaced by the `[test]` extra).
- The root `media.json`: an outdated copy of `tarang/media/media.json` that nothing read (it still
  pointed `sio2` to the microsphere data).
- The top-level packages (`media`, `geometries`, `waveguide`, `ring_resonator`,
  `grating_coupler`, `edge_coupler`, `utilities`) and the pre-v0.1.0 package names
  (`gratingCoupler`, `edgeCoupler`, `ringResonator`). They are not aliased:
  `python -m tarang.migrate` rewrites old imports (below).

### Upgrading from pre-0.1.0 code

**Imports.** Run the migration tool on your scripts and notebooks; it rewrites only the
import statements, so the rest of your code keeps working unchanged:

```bash
python -m tarang.migrate path/to/your/scripts            # dry run: shows what would change
python -m tarang.migrate path/to/your/scripts --write    # apply
```

| Old import | New import |
|---|---|
| `from media import get_medium` | `from tarang.media import get_medium` |
| `import geometries.ridge_waveguide as rw` | `import tarang.geometries.ridge_waveguide as rw` |
| `import waveguide` | `from tarang import waveguide` |
| `from grating_coupler import GratingCoupler` | `from tarang.grating_coupler import GratingCoupler` |
| `import gratingCoupler`, `edgeCoupler`, `ringResonator` | `tarang.grating_coupler`, `tarang.edge_coupler`, `tarang.ring_resonator` |
| `python -m waveguide.dispersion_mapping.sweep` | `python -m tarang.waveguide.dispersion_mapping.sweep` |

**Names.** These worked with a `DeprecationWarning` from v0.1.0 and were removed in
v0.2.0; using one now stops with an error that names the new one.

| Old name | New name |
|---|---|
| `edgeCoupler`, `ringResonator`, `halfringResonator`, `partialRingResonator`, `resonatorArc` | `EdgeCoupler`, `RingResonator`, `HalfRingResonator`, `PartialRingResonator`, `ResonatorArc` |
| `sub_medium`, `substrate_medium` (waveguide, edge coupler, rings, arc) | `box_medium` |
| `substrate_height` (waveguide, edge coupler, rings) | `box_height` |
| `substrate_medium`, `substrate_height` (grating coupler: the Si handle) | `handle_medium`, `handle_height` |
| `cladding_medium`, `cladding_height` | `top_cladding_medium`, `top_cladding_height` |
| `wavelength0`, `wavelength0_um` | `wavelength_um` |
| `fine_min_steps_per_wvl`, `coarse_min_steps_per_wvl` | `fine_steps_per_wvl`, `coarse_steps_per_wvl` |
| `port_buffer_um` (resonator arc) | `input_monitor_distance_um`, `output_monitor_distance_um`, `source_boundary_offset_um` |

**Example results.** The example notebooks are now in `examples/` and save their results
in `examples/example_results/`. If you ran them before, move your old `example_results/`
folder into `examples/` so that their cached cloud results are reused rather than run
(and paid for) again. Cached results are matched by simulation fingerprint, so a moved
folder is safe to reuse.

**Names.** These still work, with a warning, until v0.2.0:

| Old | New |
|---|---|
| `edgeCoupler` (class) | `EdgeCoupler` |
| `ringResonator`, `halfringResonator`, `partialRingResonator` | `RingResonator`, `HalfRingResonator`, `PartialRingResonator` |
| `resonatorArc` | `ResonatorArc` |
| `sub_medium`, `substrate_medium` (oxide under the core) | `box_medium` |
| `substrate_height` (oxide thickness) | `box_height` |
| `substrate_medium`, `substrate_height` in the **grating coupler** (Si wafer) | `handle_medium`, `handle_height` |
| `cladding_medium`, `cladding_height` | `top_cladding_medium`, `top_cladding_height` |
| `wavelength0`, `wavelength0_um` | `wavelength_um` |
| `fine_min_steps_per_wvl`, `coarse_min_steps_per_wvl` | `fine_steps_per_wvl`, `coarse_steps_per_wvl` |

The grating coupler used `substrate_*` for the silicon handle while the other devices
used it for the oxide, so each function maps its own old names to their old meaning:
existing calls keep their behaviour. Passing an old and a new name together raises
`TypeError`.

Cached results from before v0.1.0 are reused automatically when the stored simulation
matches the new one exactly; otherwise TARANG explains what differs and runs again. Old
result folders are never modified or deleted.

[Unreleased]: https://github.com/loqm/tarang/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/loqm/tarang/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/loqm/tarang/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/loqm/tarang/compare/v0.1.5...v0.2.0
[0.1.5]: https://github.com/loqm/tarang/compare/v0.1.3...v0.1.5
[0.1.3]: https://github.com/loqm/tarang/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/loqm/tarang/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/loqm/tarang/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/loqm/tarang/releases/tag/v0.1.0
