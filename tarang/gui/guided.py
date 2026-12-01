"""The guided design screens of the GUI (Streamlit); the logic is in ``wizard.py``.

Left: the steps of this design with their status. Right: the chosen step: a drawing of
what it designs, its settings, Run (local steps) or Estimate cost then Run (cloud steps),
and once it has run, what it recommends, its key numbers and its figures.
"""
from __future__ import annotations

from pathlib import Path

from tarang.gui import data, illustrations as il, theme, wizard as wz

try:
    import streamlit as st
except ImportError:                    # the gui extra is missing; python -m tarang.gui says how
    st = None

ICON = {"done": "✅", "choose": "🟡", "changed": "🔁", "skipped": "⏭️", "to do": "⚪"}
STATUS_TEXT = {"done": "done", "choose": "waiting for your choice", "changed": "settings changed: run again",
               "skipped": "skipped or off", "to do": "not run yet"}


# step buttons: the whole title on one or two lines, left-aligned (no "…")
NAV_CSS = """<style>
div[class*="st-key-nav-"] button {justify-content: flex-start; text-align: left; height: auto;
  min-height: 2.5rem; padding-top: .35rem; padding-bottom: .35rem}
div[class*="st-key-nav-"] button p, div[class*="st-key-nav-"] button div {white-space: normal;
  overflow: visible; text-overflow: clip; text-align: left}
[data-testid="stCheckbox"] label p, [data-testid="stCheckbox"] label div {white-space: normal;
  overflow: visible; text-overflow: clip}
</style>"""


def _img(svg: str, width: int = 320) -> None:
    st.markdown(il.as_img(svg, width), unsafe_allow_html=True)


def _table(rows, **kw):
    if rows:
        st.dataframe(rows, hide_index=True, **kw)


def _current(run: Path, steps, statuses) -> str:
    key = f"step:{run}"
    keys = [s.key for s in steps]
    cur = st.session_state.get(key)
    if cur not in keys:
        cur = next((s.key for s in steps if statuses[s.key] != "done"), keys[-1])
        st.session_state[key] = cur
    return cur


def _go(run: Path, key: str) -> None:
    st.session_state[f"step:{run}"] = key


# ------------------------------------------------------------------ the page
def page(run: Path, live_log) -> None:
    try:
        cfg = data.load_config(run)
    except Exception as err:                                          # noqa: BLE001
        st.error(f"design.toml not readable: {err}")
        return
    steps = wz.steps_for(cfg)
    rows = data.stage_rows(run)
    statuses = {s.key: wz.step_status(run, s, rows) for s in steps}
    cur = _current(run, steps, statuses)
    st.markdown(NAV_CSS + SMOOTH_CSS, unsafe_allow_html=True)
    nav, main = st.columns([1.15, 3.3], gap="medium")
    with nav:
        st.markdown(theme.heading("Steps"), unsafe_allow_html=True)
        for i, s in enumerate(steps, 1):
            label = f"{ICON[statuses[s.key]]} {i}. {s.title}"
            if st.button(label, key=f"nav-{s.key}", width="stretch",
                         type="primary" if s.key == cur else "secondary"):
                _go(run, s.key)
                st.rerun()
        done = sum(1 for s in steps if statuses[s.key] in ("done", "skipped"))
        st.progress(done / len(steps), text=f"{done} of {len(steps)} steps done")
        st.caption("  \n".join(f"{ICON[k]} {STATUS_TEXT[k]}" for k in ICON))
    with main:
        s = wz.step(cur)
        i = [x.key for x in steps].index(cur)
        st.subheader(f"Step {i + 1} of {len(steps)}: {s.title}")
        st.caption(s.explain)
        bad = wz.problems(cfg)
        if bad:
            st.error("**A setting cannot be right; fix it before running a step:**  \n"
                     + "  \n".join(f"`{k}`: {v}" for k, v in bad.items())
                     + ("" if s.key == "start" else "  \n(The film, BOX and fibre are set in step 1.)"))
        if s.key == "start":
            start_step(run, cfg)
        else:
            stage_step(run, cfg, s, statuses[s.key], live_log)
        st.divider()
        b1, _, b2 = st.columns([1, 3, 1])
        if i > 0 and b1.button("← Back", key="back"):
            _go(run, steps[i - 1].key)
            st.rerun()
        if i < len(steps) - 1 and b2.button("Next →", key="next", type="primary"
                                            if statuses[cur] in ("done", "skipped") else "secondary"):
            _go(run, steps[i + 1].key)
            st.rerun()


# ------------------------------------------------------------------ figures
SMOOTH_CSS = """<style>
html, body, [data-testid="stAppViewContainer"], [data-testid="stMain"], section.main {
  scroll-behavior: smooth; }
.tarang-toc a { text-decoration: none; }
.tarang-fig-anchor { scroll-margin-top: 4.5rem; }
</style>"""


def figure_style_bar(run: Path, key: str) -> list[str]:
    """Which styles the figures are drawn in, as checkboxes (screen always; paper IEEE, your
    journal's widths, slides as ticked): kept in design.toml (``[run] figure_styles``), so the
    next runs draw them all and the report uses them. A button redraws every kept figure of
    this design in the ticked styles (free: no simulation). Returns the ticked styles,
    'screen' first."""
    from tarang import figures as figs
    from tarang.design.config import figure_styles
    cfg = data.load_config(run)
    cur = figure_styles(cfg)
    st.markdown("<small><b>Figure styles</b> · the numbers are the same in every style; each "
                "style has its own folder</small>", unsafe_allow_html=True)
    cols = st.columns(len(figs.STYLES))
    helps = {"screen": "As drawn, for this window and the report. Always drawn.",
             "paper": "IEEE column widths (3.5 / 7.16 in), 7–9 pt text, dashes where colours "
                      "print as one grey, panel letters, titles moved to the caption. "
                      "figures_paper/.",
             "custom": "The paper rules at your journal's column and page widths (set below). "
                       "figures_custom/.",
             "slides": "16:9 slides: 6 / 12 in wide, 13–18 pt text, thick lines. "
                       "figures_slides/."}
    ticked = []
    for c, s in zip(cols, figs.STYLES):
        on = c.checkbox(figs.STYLE_LABELS[s], value=(s in cur), disabled=(s == "screen"),
                        key=f"figstyle:{s}:{key}:{run}", help=helps[s])
        if on or s == "screen":
            ticked.append(s)
    widths = list(cfg.run.figure_widths_in)
    if "custom" in ticked:
        a, b, _ = st.columns([1, 1, 2])
        widths = [a.number_input("1 column (in)", value=float(widths[0]), min_value=1.0,
                                 max_value=20.0, step=0.01, key=f"w1:{key}:{run}",
                                 help="Width of a figure with one column of panels: your "
                                      "journal's column width (IEEE 3.5 in, A4 single column "
                                      "about 3.3 in)."),
                  b.number_input("2 columns (in)", value=float(widths[1]), min_value=1.0,
                                 max_value=20.0, step=0.01, key=f"w2:{key}:{run}",
                                 help="Width of a figure with several columns of panels: your "
                                      "journal's page (text) width (IEEE 7.16 in).")]
    if ticked != cur or widths != list(cfg.run.figure_widths_in):
        msg = wz.save_fields(run, {"run.figure_styles": ticked, "run.figure_widths_in": widths})
        if msg:
            st.error(msg)
    n_src = len(figs.sources(run))
    extra = [s for s in ticked if s != "screen"]
    c1, c2 = st.columns([1, 2])
    if extra and n_src:
        if c1.button(f"Redraw {n_src} figures in {len(extra)} style"
                     + ("s" if len(extra) > 1 else ""), key=f"restyle:{key}:{run}",
                     disabled=bool(data.job(run).get("running")),
                     help="From the figures as drawn, with the same numbers: no simulation, "
                          "nothing to pay. Each style into its own folder: "
                          + ", ".join(figs.STYLE_SPECS[s]["folder"] + "/" for s in extra) + "."):
            notes: list = []
            with st.spinner("Redrawing…"):
                done = figs.restyle(run, extra, formats=cfg.run.figure_formats,
                                    dpi=cfg.run.figure_dpi, widths=widths, notes=notes)
            st.success(f"{len(done)} figures redrawn: "
                       + ", ".join(figs.STYLE_SPECS[s]["folder"] + "/" for s in extra) + ".")
            for m in notes[:5]:
                st.caption(m)
        else:
            drawn = {s: (len(list((run / figs.STYLE_SPECS[s]["folder"]).rglob("*.png")))
                         if (run / figs.STYLE_SPECS[s]["folder"]).exists() else 0) for s in extra}
            c2.caption("Drawn so far: " + ", ".join(f"{figs.STYLE_LABELS[s].split(',')[0].split(' (')[0]}"
                                                    f" {n}" for s, n in drawn.items()))
    elif extra and not n_src:
        c2.caption("This design's figures were made before v0.2.0 kept them: run a step "
                   "again (local steps are free) to redraw its figures in other styles.")
    return ticked


def _figure_cards(run: Path, figs_list, key: str, style="screen", toc: bool = True) -> None:
    """Each figure in a card: its title, what it shows and why it is there, the figure, the
    caption the paper styles move off the figure, and its numbers to download. ``style``: the
    ticked styles (a list, or one style): with more than one drawn for a figure, the card has
    a tab per style to compare them. An edited version (figures_edited/) gets its own tab.
    Several figures get a contents list that scrolls to each."""
    from tarang import figures as fg
    from tarang.gui import figure_notes as fn
    styles = [style] if isinstance(style, str) else list(style or ["screen"])
    if "screen" not in styles:
        styles = ["screen"] + styles
    figs_list = [Path(f) for f in figs_list]
    if toc and len(figs_list) > 3:
        items = " · ".join(f'<a href="#{fn.anchor(f.name)}">{fn.note(f.name)[0]}</a>'
                           for f in figs_list)
        st.markdown(f'<div class="tarang-toc"><small>Jump to: {items}</small></div>',
                    unsafe_allow_html=True)
    for f in figs_list:
        title, what, why = fn.note(f.name)
        views = [(s, fn.styled(f, s)) for s in styles]
        views = [(s, p) for s, p in views if s == "screen" or p != f]   # drawn in that style
        edited = fg.edited_path(f).with_suffix(".png")
        if edited.exists():
            views.append(("edited", edited))
        with st.container(border=True):
            st.markdown(f'<div id="{fn.anchor(f.name)}" class="tarang-fig-anchor"></div>'
                        f'<b style="font-size:1.05rem">{title}</b> '
                        f'<small style="opacity:0.6">· {f.name}</small>', unsafe_allow_html=True)
            if what:
                st.markdown(f"<small><b>Shows</b> {what}<br><b>Why</b> {why}</small>",
                            unsafe_allow_html=True)
            if len(views) == 1:
                _figure_view(run, f, views[0][0], views[0][1], key)
            else:
                labels = [("Edited" if s == "edited" else
                           fg.STYLE_LABELS[s].split(" (")[0].split(",")[0]
                           + (" (journal)" if s == "custom" else "")) for s, _ in views]
                for tab, (s, p) in zip(st.tabs(labels), views):
                    with tab:
                        _figure_view(run, f, s, p, key)


def _figure_view(run: Path, f: Path, style: str, shown: Path, key: str) -> None:
    """One figure in one style: the picture, its caption and its numbers."""
    from tarang.gui import figure_notes as fn
    st.image(str(shown), width="stretch")
    if style == "edited":
        st.caption(f"Edited in the plot editor: {shown.stem}_edit.json holds every change. "
                   "The numbers are the kept figure's; the report uses this version.")
        return
    cap = fn.caption_of(shown) if shown != f else None
    if cap:
        st.caption("Caption: " + " ".join(
            f"{k}: {v}" if k not in ("figure", "panel") else str(v)
            for k, v in cap.items() if not isinstance(v, list))[:600])
    extras = [p for p in (shown.with_name(shown.stem + "_data.csv"),
                          shown.with_name(shown.stem + "_meta.json")) if p.exists()]
    if extras:
        cols = st.columns(len(extras) + 2)
        for j, p in enumerate(extras):
            cols[j].download_button(
                "Numbers (CSV)" if p.suffix == ".csv" else "Labels (JSON)", p.read_bytes(),
                file_name=f"{run.name}_{p.name}", key=f"dl:{key}:{style}:{p}")


# ------------------------------------------------------------------ step 1
def start_step(run: Path, cfg) -> None:
    goal, coupling = wz._goal(cfg), wz._coupling(cfg)
    st.markdown("##### 1. What is the chip for?")
    a, b = st.columns(2)
    with a:
        _img(il.ring_bus())
    with b:
        _img(il.spirals())
    goal_new = st.radio("Goal", ["comb_ring", "loss_test"], index=0 if goal == "comb_ring" else 1,
                        format_func=lambda k: wz.CHOICE_LABELS[k], horizontal=True,
                        label_visibility="collapsed", key=f"goal:{run}",
                        help="Ring for a comb: dispersion, ring, gap, couplers and the LLE "
                             "inputs. Test waveguides: spirals and a cutback to measure the "
                             "propagation loss of your process first.")
    st.markdown("##### 2. How does light get on and off the chip?")
    a, b = st.columns(2)
    with a:
        _img(il.grating_uniform())
    with b:
        _img(il.edge_coupler())
    coupling_new = st.radio("Coupling", ["grating", "edge"], index=0 if coupling == "grating" else 1,
                            format_func=lambda k: wz.CHOICE_LABELS[k], horizontal=True,
                            label_visibility="collapsed", key=f"coupling:{run}",
                            help="Grating couplers: light in and out from above with a cleaved "
                                 "fibre, no chip dicing. Edge couplers: a lensed fibre at the "
                                 "polished chip edge, broadband and polarisation-friendly.")
    values = {"run.goal": goal_new, "run.coupling": coupling_new}
    if coupling_new == "grating":
        st.markdown("##### 3. Which grating couplers?")
        st.caption("The uniform grating is always designed. The apodised and focusing gratings are "
                   "extra steps (small priced runs); the better one is used on the mask, and "
                   "`layout.coupler` can put every kind side by side.")
        a, b, c = st.columns(3)
        with a:
            _img(il.grating_uniform(), 260)
            st.checkbox("Uniform", value=True, disabled=True, key="gc_u",
                        help="Always designed: one period and fill factor along the whole "
                             "grating (2D FDTD).")
        with b:
            _img(il.grating_apodised(), 260)
            values["apodise.run"] = st.checkbox(
                "Apodised", value=bool(cfg.apodise.run), key="gc_a",
                help="Also design a grating whose teeth change along its length, to shape the "
                     "beam to the fibre mode: higher efficiency, a few more 2D runs (priced).")
        with c:
            _img(il.grating_focusing(), 260)
            values["focus.run"] = st.checkbox(
                "Focusing", value=bool(cfg.focus.run), key="gc_f",
                help="Also design a compact focusing grating with curved teeth (no long "
                     "taper); checked in one 3D run (priced).")
    else:
        st.markdown("##### 3. Your lensed fibre")
        a, b = st.columns([1, 1.2])
        with a:
            _img(il.lensed_fibre(float(cfg.edge.fiber_mfd_um)), 300)
        with b:
            from tarang.design import fibres
            opts = [fibres.OWN, *fibres.names_for(float(cfg.run.wavelength_um))]
            cur = str(getattr(cfg.edge, "fiber", "") or fibres.OWN)
            pick = st.selectbox(
                "Fibre at the facet", opts, index=opts.index(cur) if cur in opts else 0,
                format_func=lambda n: "Lensed fibre (enter its spot)" if n == fibres.OWN
                else fibres.label(n, float(cfg.run.wavelength_um)),
                help="A cleaved fibre butt-coupled to the facet: its datasheet MFD is used. A "
                     "lensed fibre: enter its spot size from its datasheet.")
            values["edge.fiber"] = "" if pick == fibres.OWN else pick
            if pick != fibres.OWN:
                note = fibres.note(pick, float(cfg.run.wavelength_um))
                if note:
                    st.caption(note)
            values["edge.fiber_mfd_um"] = st.number_input(
                "Spot size, MFD (µm)", value=float(cfg.edge.fiber_mfd_um), min_value=0.5, step=0.1,
                help="Mode-field diameter of the lensed fibre's spot (datasheet).")
            values["edge.mfd_tolerance_um"] = st.number_input(
                "Its tolerance ± (µm)", value=float(cfg.edge.mfd_tolerance_um), min_value=0.0, step=0.1,
                help="How far the real spot size may differ from the datasheet value; the "
                     "facet is chosen to stay good over this range.")
            st.caption("The waveguide widens to a wide facet at the chip edge (no top cladding "
                       "needed).")
    st.markdown("##### 4. Wavelength, film and materials")
    a, b, c = st.columns(3)
    values["run.name"] = a.text_input("Design name", value=str(cfg.run.name),
                                      help="Names the folder under design_runs and every "
                                           "exported file (letters, digits, _ and -).")
    values["run.wavelength_um"] = b.number_input("Design wavelength (µm)", value=float(cfg.run.wavelength_um),
                                                 min_value=0.3, max_value=5.0, step=0.01, format="%.3f",
                                                 help="The pump wavelength in vacuum, µm "
                                                      "(1.55 for 1550 nm). Every design is made "
                                                      "for this wavelength.")
    film = c.text_input("Film thickness, if fixed (µm)", value="" if cfg.stack.core_height_um is None
                        else f"{cfg.stack.core_height_um:g}", placeholder="e.g. 0.7; empty: heights are mapped",
                        help="In µm (0.7 for a 700 nm film): the wafer you have or ordered. Empty: "
                             "several heights are mapped in the Cross-section step.")
    wl = float(values["run.wavelength_um"])
    a, b, c = st.columns(3)
    values["materials.core"] = _material_picker(a, "Core material", "core", cfg.materials.core, run, wl)
    values["materials.box"] = _material_picker(b, "BOX material", "box", cfg.materials.box, run, wl)
    values["materials.cladding"] = _material_picker(c, "Top cladding", "cladding",
                                                    cfg.materials.cladding, run, wl)
    _crystal_panel(run, cfg, values)
    a, b, c = st.columns(3)
    values["stack.box_height_um"] = a.number_input("BOX thickness (µm)", value=float(cfg.stack.box_height_um),
                                                   min_value=0.5, step=0.5,
                                                   help="The buried oxide under the core. Thick "
                                                        "enough (a few µm) keeps the mode off the "
                                                        "silicon handle; the gratings' "
                                                        "efficiency also depends on it.")
    if str(values["materials.cladding"]).lower() not in {"air", "none", ""}:
        values["stack.cladding_height_um"] = b.number_input(
            "Top cladding thickness (µm)", value=float(cfg.stack.cladding_height_um), min_value=0.1,
            step=0.5, help="The deposited cladding above the core, measured from the BOX top.")
    presets = wz._choices()["ring.loss_preset"]
    values["ring.loss_preset"] = st.selectbox(
        "Propagation loss to start from (each from a publication; your measured values replace them)",
        presets, index=presets.index(cfg.ring.loss_preset) if cfg.ring.loss_preset in presets else 0,
        format_func=wz.preset_label, key=f"preset:{run}",
        help="The scattering and absorption loss the ring and the device stages start from, "
             "each from a published process (Help → References). Measured a ring's Q or a "
             "cutback? Enter it under Your measured values: it replaces these.")
    st.caption(wz.preset_detail(values["ring.loss_preset"])
               + " For an air-clad, fully etched film, typical_ebl is the realistic start; the "
                 "other two papers are oxide-clad.")
    shape_problem = _shape_panel(run, cfg, values, film)
    if st.button("Save and continue", type="primary", disabled=bool(shape_problem)):
        try:
            values["stack.core_height_um"] = float(film) if film.strip() else None
        except ValueError:
            st.error("Film thickness: a number in µm (0.7 for 700 nm), or empty.")
            return
        if not str(values["materials.core"]).strip():
            st.error("Core material: pick one, or type a media.json key or a CSV path.")
            return
        msg = wz.save_fields(run, values)
        if msg:
            st.error(msg)
        else:
            wz.mark_choices_saved(run)
            new = data.load_config(run)
            steps = wz.steps_for(new)
            _go(run, steps[1].key)
            st.rerun()


def _crystal_panel(run: Path, cfg, values: dict) -> None:
    """When a picked material is a crystal: its cut (written to [stack] crystal_cut, 'z' by
    default) and which index each polarisation sees, or why the cut is not supported."""
    names = wz.crystals_picked(values)
    if not names:
        values["stack.crystal_cut"] = ""
        values["stack.propagation"] = ""
        return
    cur = str(cfg.stack.crystal_cut or "z")
    cuts = list(wz.CRYSTAL_CUTS)
    cut = st.selectbox("Crystal cut (the crystal axis normal to the chip)", cuts,
                       index=cuts.index(cur) if cur in cuts else 0,
                       format_func=lambda k: wz.CRYSTAL_CUTS[k], key=f"cut:{run}",
                       help="A uniaxial crystal has a different index along its optic axis. "
                            "With the optic axis vertical (z-cut) every direction in the chip "
                            "plane is the same, so rings are exact; an x- or y-cut ring is not "
                            "supported yet.")
    values["stack.crystal_cut"] = cut
    values["stack.propagation"] = ""
    level, msg = wz.crystal_notice(names, cut)
    (st.error if level == "error" else st.info)(msg)


def _material_picker(col, label: str, role: str, current, run: Path, wl: float) -> str:
    """A material from the registry, or OTHER with a typed key or CSV path; its line of
    properties at the design wavelength underneath."""
    opts = wz.material_options(role)
    cur = str(current or ("air" if role == "cladding" else ""))
    idx = opts.index(cur) if cur in opts else len(opts) - 1
    pick = col.selectbox(label, opts, index=idx, key=f"mat:{role}:{run}",
                         format_func=lambda k: k if k == wz.OTHER else il._short(k) + f"  ({k})",
                         help="From TARANG's material registry: each with its index table, Kerr "
                              "index, thermo-optic coefficient and transparency window, and their "
                              "sources (Help → References). 'other' takes any media.json key "
                              "or your own CSV (wavelength in µm, n, k).")
    if pick == wz.OTHER:
        pick = col.text_input(f"{label}: key or CSV path", value="" if cur in opts else cur,
                              key=f"mat-other:{role}:{run}",
                              help="A key in tarang/media/media.json, or the path of a CSV with "
                                   "columns wavelength (µm), n, k.").strip()
    if pick:
        col.caption(wz.material_caption(pick, wl))
    return pick


def _shape_panel(run: Path, cfg, values: dict, film: str) -> str:
    """Step 1, section 5: the cross-section shape, its settings and a live drawing of the
    stack (redrawn on every change). Puts the [stack] settings in ``values``; returns ''
    or why this shape cannot be built (Save is then disabled)."""
    from tarang.waveguide.dispersion_mapping.profile import Profile
    st.markdown("##### 5. Cross-section shape")
    st.caption("How the core is etched and what it stands on. The drawing follows your "
               "choices; the map then varies the core's height and width.")
    shapes = list(wz.SHAPES)
    cur = wz.shape_of(cfg)
    left, right = st.columns([1, 1.1])
    with left:
        shape = st.radio("Shape", shapes, index=shapes.index(cur),
                         format_func=lambda k: wz.SHAPES[k][0], key=f"shape:{run}",
                         help="How the core is etched and what it stands on. Enters every mode "
                              "solve and every 3D run that holds the waveguide.")
        stk = cfg.stack
        given = {}
        if shape in ("rib", "pedestal"):
            given["slab_um"] = st.number_input(
                "Slab thickness left by the etch (µm)", value=float(stk.slab_um or 0.1),
                min_value=0.0, step=0.01, format="%.3f", key=f"slab:{run}",
                help="Core material left at the bottom of a partial etch, µm; thinner than the "
                     "film.")
        if shape == "pedestal":
            given["slab_width_um"] = st.number_input(
                "Slab width (µm)", value=float(stk.slab_width_um or 3.0), min_value=0.0, step=0.1,
                key=f"slabw:{run}", help="Total width of the slab, centred under the core; "
                                          "wider than the core.")
        if shape == "recess":
            given["box_recess_um"] = st.number_input(
                "BOX etched beside the core (µm)", value=float(stk.box_recess_um or 0.3),
                min_value=0.0, step=0.05, format="%.3f", key=f"rec:{run}",
                help="How deep the BOX is etched away beside the core (an oxide window), µm; "
                     "the cladding (or air) fills it.")
            given["box_undercut_um"] = st.number_input(
                "Undercut under each core edge (µm)", value=float(stk.box_undercut_um or 0.0),
                min_value=0.0, step=0.01, format="%.3f", key=f"und:{run}",
                help="How far the etch reaches back under each core edge, µm (an isotropic "
                     "etch); less than half the core width.")
            opts_p = ["(the BOX)"] + wz.material_options("box")[:-1]
            ped = st.selectbox("Pedestal material", opts_p,
                               index=opts_p.index(stk.pedestal_material)
                               if stk.pedestal_material in opts_p else 0, key=f"ped:{run}",
                               help="What the pedestal under the core is made of: the BOX "
                                    "itself, or another layer deposited under the core.")
            given["pedestal_material"] = "" if ped == "(the BOX)" else ped
        if shape == "damascene":
            given["damascene"] = True
            st.caption("The BOX material beside the core up to its top; the top cladding (or "
                       "air) above. The BOX thickness is the oxide under the trench.")
    vals = wz.shape_values(shape, given)
    values.update(vals)
    try:
        H_film = float(film) if film.strip() else None
    except ValueError:
        H_film = None
    H, W = wz.preview_size(cfg)
    H = H_film or H
    box = float(values.get("stack.box_height_um", cfg.stack.box_height_um))
    problem = wz.shape_problem(vals, H, W, box)
    v = {k.split(".", 1)[1]: x for k, x in vals.items()}
    prof = Profile(slab_um=float(v["slab_um"]), slab_width_um=v["slab_width_um"],
                   recess_um=float(v["box_recess_um"]), undercut_um=float(v["box_undercut_um"]),
                   pedestal=str(v["pedestal_material"]), trench=bool(v["damascene"]))
    with right:
        _img(il.cross_section(H, W, box, values.get("materials.cladding", cfg.materials.cladding),
                              values.get("materials.core", cfg.materials.core),
                              values.get("materials.box", cfg.materials.box),
                              None if problem else prof,
                              title=f"Your stack (drawn at {H * 1e3:.0f} × {W * 1e3:.0f} nm)"), 360)
        if problem:
            st.error(f"This shape cannot be built: {problem}.")
    return problem


# ------------------------------------------------------------------ the other steps
def settings_form(run: Path, cfg, s) -> None:
    infos = wz.visible_fields(cfg, s)
    if not infos:
        return
    with st.form(f"form:{s.key}"):
        raw = {}
        cols = st.columns(2)
        for k, info in enumerate(infos):
            c = cols[k % 2]
            label = info["label"]
            key = f"f:{info['dotted']}"
            if info["kind"] == "bool":
                raw[info["dotted"]] = c.checkbox(label, value=bool(info["value"]), help=info["help"], key=key)
            elif info["kind"] == "choice":
                opts = info["choices"]
                v = info["value"] if info["value"] is not None else opts[0]
                raw[info["dotted"]] = c.selectbox(label, opts, index=opts.index(v) if v in opts else 0,
                                                  help=info["help"], key=key)
            elif info["kind"] == "int":
                raw[info["dotted"]] = c.number_input(label, value=int(info["value"]), step=1,
                                                     help=info["help"], key=key)
            elif info["kind"] == "float":
                raw[info["dotted"]] = c.number_input(label, value=float(info["value"]), help=info["help"],
                                                     format="%g", key=key)
            else:
                dflt = wz.default_text(cfg, info["dotted"], run)
                empty = not wz.show_value(info)
                raw[info["dotted"]] = c.text_input(
                    label, value=wz.show_value(info), placeholder=f"empty: {dflt}" if dflt else "",
                    help=info["help"] + (f"  Empty: {dflt}." if dflt else ""), key=key)
                if dflt and empty:
                    c.caption(f"Empty, so: **{dflt}**")
        if st.form_submit_button("Save settings"):
            try:
                vals = {i["dotted"]: wz.parse_value(i, raw[i["dotted"]]) for i in infos}
            except (TypeError, ValueError) as err:
                st.error(f"Not saved: {err}")
                return
            msg = wz.save_fields(run, vals)
            st.error(f"Not saved: {msg}") if msg else st.success("Saved in design.toml.")


def run_controls(run: Path, s, status: str, live_log) -> None:
    job = data.job(run)
    running = bool(job.get("running")) or bool(wz.problems(data.load_config(run)))
    missing = wz.missing_before(run, s)
    if missing and not running:
        st.warning("Needs the earlier step(s) first: " + ", ".join(missing))
    cloud = wz.is_cloud(s)
    pkey = f"price:{run}:{s.key}"
    # a finished price-only run of this step: read its total
    if not running and job and "--price-only" in job.get("argv", []) and \
            ",".join(s.stages) in " ".join(job.get("argv", [])):
        tot = wz.price_total(data.log_tail(run, 400))
        if tot is not None:
            st.session_state[pkey] = tot
    price = st.session_state.get(pkey)
    again = status in ("done", "skipped")
    c1, c2, c3 = st.columns([1.3, 1.6, 1])
    if cloud:
        if c1.button("Estimate cost", disabled=running, key=f"est:{s.key}",
                     help="Goes through the step and prints every cloud estimate; nothing that costs "
                          "runs (free local parts do run)."):
            wz.run_step(run, s, "price", again=again)
            st.rerun()
        if price is None:
            c2.caption("Estimate the cost first.")
        label = (f"Run (up to {price:.3f} FC)" if price else "Run (free: saved results)") \
            if price is not None else "Run"
        if c2.button(label, type="primary", disabled=running or price is None, key=f"run:{s.key}"):
            wz.run_step(run, s, "run", spend_cap=round(price * 1.05 + 0.005, 3), again=again)
            st.session_state.pop(pkey, None)
            st.rerun()
    else:
        if c1.button("Run again (free)" if again else "Run (free)", type="primary", disabled=running,
                     key=f"run:{s.key}"):
            wz.run_step(run, s, "run", again=again)
            st.rerun()
    if c3.button("Stop", disabled=not job.get("running"), key=f"stop:{s.key}",
                 help="Like Ctrl+C: finished stages and cloud runs are kept."):
        data.stop(run)
    st.fragment(run_every=2)(live_log)(str(run))


def cross_section_choice(run: Path) -> None:
    """Every candidate of the map (most robust first): tick some and compare them side by side
    (local, free), then choose one and check it."""
    cands = wz.candidates(run)
    if not cands:
        return
    running = bool(data.job(run).get("running"))
    status = wz.choice_status(run) if running else None
    if status:
        st.info("⏳ " + status)
    st.markdown(f"**Choose the cross-section**: all {len(cands)} candidates of the map, most robust "
                "first. Tick the ones to compare side by side (their tolerance box, a bend, mode "
                "profiles and D over the band; local, free, a few minutes each), then choose.")
    ticked = set(wz.compare_list(run)) or {wz.hw_key(c) for c in cands[:4]}
    cols = wz.candidate_columns(cands)
    rows = [dict(compare=wz.hw_key(c) in ticked, **{k: c.get(k) for k in cols})
            for c in cands]
    edited = st.data_editor(rows, hide_index=True, key="xs_table", width="stretch",
                            disabled=list(cols),
                            column_config={"compare": st.column_config.CheckboxColumn(
                                "compare", help="Tick to compare this candidate side by side "
                                                "(local, free).")})
    chosen = [wz.hw_key(c) for c, r in zip(cands, edited) if r.get("compare")]
    if st.button(f"Compare the {len(chosen)} ticked candidates (free)", disabled=running or not chosen,
                 key="xs_compare"):
        msg = wz.compare_candidates(run, chosen)
        if msg:
            st.error(msg)
        else:
            wz.run_step(run, wz.step("cross_section"), "run")
            st.rerun()
    comp = wz.comparison(run)
    if comp:
        with st.container(border=True):
            st.markdown(f"**Compared** at {comp.get('steps')} steps/λ; bend R = {comp.get('radius_um')} µm")
            _table(comp.get("rows") or [])
            _figure_cards(run, wz.comparison_figures(run), "compare", "screen", toc=False)
    done = {wz.hw_key(r) for r in (comp or {}).get("rows") or []}
    labels = [f"{c['H_um']} × {c['W_um']} µm: D = {wz.cand_D(c):.0f} ps/(nm·km), "
              f"{c.get('target_neighbours', '?')} neighbours also targets"
              + ("  (recommended)" if k == 0 else "") + ("  (compared)" if wz.hw_key(c) in done else "")
              for k, c in enumerate(cands)]
    i = st.selectbox("Cross-section", range(len(cands)), format_func=lambda k: labels[k], key="xs_pick",
                     help="The core height × width every later step uses. The first is the most "
                          "robust target (most neighbours within the tolerance box also targets).")
    if st.button("Use this cross-section and check it", type="primary", disabled=running):
        msg = wz.choose_cross_section(run, cands[i]["H_um"], cands[i]["W_um"])
        if msg:
            st.error(msg)
        else:
            wz.run_step(run, wz.step("cross_section"), "run")
            st.rerun()


def suite_panel(run: Path, s, skip=(), style="screen") -> None:
    """The step's dispersion-engineering figures (map, candidates, convergence, ...)."""
    groups = [(t, g) for t, g in wz.suite(run, s) if t not in skip]
    for k, (title, figs) in enumerate(groups):
        with st.expander(f"{title} ({len(figs)})", expanded=k < 2 and s.key == "cross_section"):
            _figure_cards(run, figs, f"{s.key}:{k}", style, toc=len(figs) > 3)
    m = data.latest_map(run) if s.key == "cross_section" else None
    p = next((q for q in (run / "tables" / "map_target_geometries.csv",
                          m / "target_geometries.csv" if m else None) if q is not None and q.exists()), None)
    if p is not None:
        with st.expander("Target geometries of the map (anomalous D, one guided TE mode)"):
            _table(data.read_csv(p), width="stretch")
            st.download_button("Download CSV", p.read_bytes(), file_name=f"{run.name}_target_geometries.csv",
                               mime="text/csv", key="dl_targets")


def results_panel(run: Path, s, status: str) -> None:
    if s.key == "cross_section" and status == "choose":
        cross_section_choice(run)
        suite_panel(run, s, skip=("Candidates compared",))     # shown in the choice above
        return
    if status not in ("done", "changed", "skipped"):
        return
    rec = wz.recommendation(run, s)
    if rec:
        with st.container(border=True):
            st.markdown(theme.heading("Recommended"), unsafe_allow_html=True)
            _table(rec["rows"])
            st.caption("Why: " + rec["why"])
            differs = any(r["in use"] not in (r["recommended"], "(result)")
                          and not r["in use"].startswith("(empty") for r in rec["rows"])
            if rec["settable"] and differs:
                if st.button("Use the recommended values", key=f"rec:{s.key}"):
                    msg = wz.apply_recommended(run, s)
                    st.error(msg) if msg else st.success("Saved. Run this step again to use them.")
    nums = wz.key_numbers(run, s)
    if nums:
        st.markdown(theme.heading("Results"), unsafe_allow_html=True)
        _table(nums)
    if s.key == "cross_section" and wz.candidates(run):
        with st.expander("Choose another cross-section"):
            cross_section_choice(run)
    figs = wz.step_figures(run, s)
    if s.key == "layout":
        p = wz.gds_preview(run)
        if p:
            st.image(str(p), caption="design.gds as it goes to the mask", width="stretch")
            gds = run / "layout" / "design.gds"
            st.download_button("Download design.gds", gds.read_bytes(), file_name=f"{run.name}_design.gds")
    style = "screen"
    if figs or wz.suite(run, s):
        st.markdown(theme.heading("Figures"), unsafe_allow_html=True)
        style = figure_style_bar(run, s.key)
    if figs:
        _figure_cards(run, figs, s.key, style)
    suite_panel(run, s, style=style)
    if s.key == "report":
        downloads(run)
        rows = data.summary_rows(run)
        if rows:
            st.markdown(theme.heading("The design in numbers"), unsafe_allow_html=True)
            _table([dict(quantity=r["quantity"], value=r["value"], unit=r["unit"]) for r in rows])
        if (run / "report.md").exists():
            with st.expander("Read the report here"):
                from tarang.gui.app import tab_report
                tab_report(run)


def downloads(run: Path) -> None:
    st.markdown(theme.heading("Downloads"), unsafe_allow_html=True)
    c1, c2, c3, c4 = st.columns(4)
    h = wz.report_html(run)
    if h:
        c1.download_button("Report (HTML)", h.encode("utf-8"), file_name=f"{run.name}_report.html",
                           mime="text/html")
        c2.download_button("Report (Markdown)", (run / "report.md").read_bytes(), file_name=f"{run.name}_report.md")
    c3.download_button("Everything (zip)", wz.design_zip(run), file_name=f"{run.name}.zip", mime="application/zip")
    bp = run / "benchmark_pack.zip"
    if bp.exists():
        c4.download_button("Benchmark pack (zip)", bp.read_bytes(), file_name=f"{run.name}_benchmark_pack.zip",
                           mime="application/zip")
    st.caption("The HTML report holds every figure; open it in a browser and print it (Save as PDF) for a "
               "PDF.")


def stage_step(run: Path, cfg, s, status: str, live_log) -> None:
    a, b = st.columns([1, 1.6], gap="large")
    with a:
        if s.picture:
            _img(s.picture(cfg), 330)
        if theme.active():
            st.markdown(f"Status {theme.pill(status, STATUS_TEXT[status])}", unsafe_allow_html=True)
        else:
            st.markdown(f"Status: **{STATUS_TEXT[status]}**")
    with b:
        settings_form(run, cfg, s)
        if s.key in ("ring", "waveguides"):
            m = cfg.measured
            if m.q_intrinsic is not None or m.propagation_loss_db_cm is not None:
                st.info("Your measured loss replaces the loss values here (see **Your measured "
                        "values** in the left panel).")
            else:
                st.caption("Measured a ring's Q or a cutback loss on your chips? Enter it under "
                           "**Your measured values** (left panel, View); it replaces these losses.")
    run_controls(run, s, status, live_log)
    if wz.is_cloud(s):
        jobs_box(run, s)
    results_panel(run, s, status)
    with st.expander("All settings (design.toml, advanced)"):
        p = run / "design.toml"
        text = st.text_area("design.toml", p.read_text(encoding="utf-8"), height=360, key=f"toml:{s.key}",
                            help="Every setting of this design with its explanation. Checked "
                                 "when saved: a file that does not read back is not saved.")
        if st.button("Save design.toml", key=f"tomlsave:{s.key}"):
            from tarang.design.config import DesignConfig
            tmp = run / ".design.toml.check"
            tmp.write_text(text, encoding="utf-8")
            try:
                DesignConfig.load(tmp)
            except Exception as err:                                  # noqa: BLE001
                st.error(f"Not saved: {err}")
            else:
                p.write_text(text, encoding="utf-8")
                st.success("Saved.")
            finally:
                tmp.unlink(missing_ok=True)


def jobs_box(run: Path, s=None, where=None) -> None:
    """The Tidy3D jobs of this step (or of the whole design), each with its link."""
    where = where or st
    rows = wz.jobs(run, s)
    title = (f"Tidy3D jobs of this step ({len(rows)})" if s is not None
             else f"Tidy3D jobs of this design ({len(rows)})")
    with where.expander(title):
        if not rows:
            st.caption("None yet. Each cloud run appears here with its link once it is submitted.")
        else:
            if s is not None:
                rows = [{k: v for k, v in r.items() if k != "step"} for r in rows]
            st.dataframe(rows, hide_index=True, width="stretch",
                         column_config={"link": st.column_config.LinkColumn("Tidy3D", display_text="open ↗")})
            st.caption("A link opens the run in the Tidy3D web interface (set-up, mesh, results; "
                       "log in with your Tidy3D account).")
        if any(not r["link"] for r in rows):
            st.caption("Runs saved before TARANG kept task records have no link yet.")
            if st.button("Find the missing links (asks Tidy3D)", key=f"backfill:{s.key if s else 'all'}"):
                from tarang.utilities.cloud_run import backfill_task_records
                n = backfill_task_records(run / "cloud")
                st.success(f"{n} link(s) found.") if n else st.info("No more found (offline, or no API key).")
