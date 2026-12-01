"""The plot editor: one kept figure of a design redrawn with changes to how it looks.

Pick a stage and one of its figures, change the colours, limits, series shown, labels and
size with a live preview, and save: ``figures_edited/<name>.png|pdf|svg`` and the recipe
``<name>_edit.json``. The kept figure (``<name>_fig.pickle``) is never changed, and nothing
is simulated. The report uses the edited version wherever one was saved. After a stage runs
again (new numbers), "Re-apply saved edits" redraws every edited figure from its new kept
figure with the same recipe. Edits never change numbers: a series can be hidden (the recipe
lists it), but not altered.
"""
from __future__ import annotations

from pathlib import Path

try:
    import streamlit as st
except ImportError:                    # the gui extra is missing; python -m tarang.gui says how
    st = None

from tarang.gui import data

LETTERS = {"keep": None, "on": True, "off": False}


def editable(run: Path) -> list[tuple[str, list[Path]]]:
    """The design's figures grouped as in the GUI, keeping those with a kept figure (only
    those can be redrawn); figures inside the design folder only."""
    from tarang import figures as figs
    run = Path(run).resolve()
    out = []
    for group, paths in data.figures(run):
        keep = [Path(p) for p in paths if figs.source_of(p).exists()
                and Path(p).resolve().is_relative_to(run)]
        if keep:
            out.append((group, keep))
    return out


def _saved(fig: Path) -> dict:
    """The recipe saved for this figure, else an empty one."""
    from tarang import figures as figs
    js = figs.edited_path(fig).with_name(fig.stem + figs.RECIPE_SUFFIX)
    if js.exists():
        try:
            return dict(figs.load_recipe(js))
        except Exception:                                     # noqa: BLE001
            pass
    return dict(figs.Recipe())


def _pair(label: str, cur, saved, key: str, help_: str):
    """Two number inputs for [min, max], shown when the box is ticked; None when not."""
    on = st.checkbox(f"Set the {label} limits", value=saved is not None, key=f"on:{key}",
                     help=help_)
    if not on:
        return None
    c1, c2 = st.columns(2)
    lo, hi = (saved or cur)
    a = c1.number_input(f"{label} min", value=float(lo), key=f"lo:{key}", format="%.6g",
                        help=f"The lower end of the {label} axis, in the axis' units.")
    b = c2.number_input(f"{label} max", value=float(hi), key=f"hi:{key}", format="%.6g",
                        help=f"The upper end of the {label} axis, in the axis' units.")
    return [a, b]


def _controls(fig: Path, panels: list[dict], saved: dict) -> dict:
    """The edit controls; returns the recipe they describe."""
    from tarang import figures as figs
    k = f"{fig}"
    r: dict = {}
    with st.expander("Style, size and files", expanded=True):
        r["base_style"] = st.selectbox(
            "Base style", list(figs.STYLES), index=list(figs.STYLES).index(saved["base_style"]),
            format_func=lambda s: figs.STYLE_LABELS[s], key=f"base:{k}",
            help="The style the edits sit on: as drawn, IEEE paper, your journal's widths "
                 "(set in Figures), or slides.")
        sized = st.checkbox("Set the size", value=saved["size_in"] is not None, key=f"sz:{k}",
                            help="Width and height of the saved figure, in inches (IEEE: "
                                 "3.5 in for one column, 7.16 in for two).")
        if sized:
            a, b = st.columns(2)
            w0, h0 = saved["size_in"] or [3.5, 2.6]
            r["size_in"] = [a.number_input("Width (in)", 1.0, 20.0, float(w0), 0.05,
                                           key=f"w:{k}", help="Figure width in inches."),
                            b.number_input("Height (in)", 0.8, 20.0, float(h0), 0.05,
                                           key=f"h:{k}", help="Figure height in inches.")]
        else:
            r["size_in"] = None
        a, b = st.columns(2)
        r["font_scale"] = a.slider("Text size", 0.5, 2.0, float(saved["font_scale"]), 0.05,
                                   key=f"fs:{k}", help="Every text of the figure times this.")
        r["letters"] = LETTERS[b.radio(
            "Panel letters", list(LETTERS),
            index=[v for v in LETTERS.values()].index(saved["letters"]), horizontal=True,
            key=f"let:{k}", help="(a), (b), ... on the panels: as the style has them, on, "
                                 "or off.")]
        a, b = st.columns(2)
        r["formats"] = a.multiselect("Files", list(figs.FORMATS), default=saved["formats"],
                                     key=f"fm:{k}", help="png (raster) and pdf / svg (vector, "
                                                         "text kept as text).") or ["png"]
        dpi_on = b.checkbox("Set the png resolution", value=saved["dpi"] is not None,
                            key=f"dpion:{k}", help="Otherwise the design's figure_dpi.")
        r["dpi"] = int(b.number_input("dpi", 50, 1200, int(saved["dpi"] or 300), 50,
                                      key=f"dpi:{k}", help="Dots per inch of the png.")) \
            if dpi_on else None
    with st.expander("Colours"):
        pals = [""] + list(figs.PALETTES)
        r["palette"] = st.selectbox(
            "Line colours", pals, index=pals.index(saved["palette"]),
            format_func=lambda s: s or "as drawn", key=f"pal:{k}",
            help="Colours of the lines and point sets, in drawing order. 'colour-blind safe' "
                 "is Okabe and Ito's palette; 'greyscale' for black-and-white print.")
        if any(p["has_map"] for p in panels):
            cms = [""] + list(figs.CMAPS)
            cur = saved["cmap"] if saved["cmap"] in cms else ""
            a, b = st.columns([2, 1])
            r["cmap"] = a.selectbox("Colour map", cms, index=cms.index(cur),
                                    format_func=lambda s: s or "as drawn", key=f"cm:{k}",
                                    help="For maps and coloured points: viridis and cividis "
                                         "read in greyscale and for colour-blind readers; RdBu "
                                         "and coolwarm for quantities with a sign.")
            r["cmap_reverse"] = b.checkbox("Reverse", value=bool(saved["cmap_reverse"]),
                                           key=f"cmr:{k}", help="The colour map backwards.")
        else:
            r["cmap"], r["cmap_reverse"] = "", False
    hidden, renamed, edits, hid_panels = [], [], {}, []
    sp = {str(i): v for i, v in (saved.get("panels") or {}).items()}
    sh = {(int(a), b) for a, b in saved["hidden_series"]}
    sr = {(int(a), b): c for a, b, c in saved["rename"]}
    for p in panels:
        i = p["panel"]
        pe0 = sp.get(str(i), {})
        with st.expander(f"Panel {i}" + (f": {p['title']}" if p["title"] else "")
                         + (f" · {p['ylabel']} against {p['xlabel']}"
                            if p["xlabel"] and p["ylabel"] else "")):
            if len(panels) > 1 and not st.checkbox(
                    "Show this panel", value=i not in saved["hidden_panels"],
                    key=f"pshow:{k}:{i}", help="Untick to leave the whole panel out."):
                hid_panels.append(i)
                continue
            pe: dict = {}
            for what, label in (("title", "Title"), ("xlabel", "x label"), ("ylabel", "y label")):
                v = st.text_input(label, value=pe0.get(what, p[what]), key=f"{what}:{k}:{i}",
                                  help=f"The panel's {label.lower()}; units in brackets, "
                                       "e.g. 'Wavelength (µm)'.")
                if v != p[what]:
                    pe[what] = v
            a, b = st.columns(2)
            pe["xscale"] = a.selectbox("x scale", ["linear", "log"],
                                       index=["linear", "log"].index(pe0.get("xscale",
                                                                             p["xscale"])),
                                       key=f"xs:{k}:{i}", help="Linear or logarithmic x axis "
                                                               "(log needs positive values).")
            pe["yscale"] = b.selectbox("y scale", ["linear", "log"],
                                       index=["linear", "log"].index(pe0.get("yscale",
                                                                             p["yscale"])),
                                       key=f"ys:{k}:{i}", help="Linear or logarithmic y axis "
                                                               "(log needs positive values).")
            for ax in "xy":
                if pe[f"{ax}scale"] == p[f"{ax}scale"] and f"{ax}scale" not in pe0:
                    pe.pop(f"{ax}scale")
            for lim in ("xlim", "ylim"):
                v = _pair(lim[0], p[lim], pe0.get(lim), f"{lim}:{k}:{i}",
                          f"Fix the {lim[0]} axis range of this panel.")
                if v is not None:
                    pe[lim] = v
            if p["has_map"] and p["clim"]:
                v = _pair("colour", p["clim"], pe0.get("clim"), f"clim:{k}:{i}",
                          "Fix the colour range of the map (the colour bar follows).")
                if v is not None:
                    pe["clim"] = v
            if p["legend"] or p["series"]:
                locs = list(figs.LEGEND_LOCS)
                cur = pe0.get("legend_loc") or ""
                choice = st.selectbox("Legend", [""] + locs, index=([""] + locs).index(cur),
                                      format_func=lambda s: s or "where it is",
                                      key=f"leg:{k}:{i}",
                                      help="Where the legend goes; 'none' hides it.")
                if choice:
                    pe["legend_loc"] = choice
            if p["series"]:
                st.markdown("<small><b>Series</b> · untick to hide; type a new name for "
                            "the legend</small>", unsafe_allow_html=True)
            for s in p["series"]:
                c1, c2 = st.columns([1, 3])
                show = c1.checkbox(s if len(s) < 28 else s[:25] + "…", value=(i, s) not in sh,
                                   key=f"show:{k}:{i}:{s}",
                                   help="Shown, or left out of this version (the recipe "
                                        "lists what is left out; the numbers stay in the "
                                        "data file).")
                if not show:
                    hidden.append([i, s])
                    continue
                if s.endswith("(map)"):
                    continue
                new = c2.text_input("Name", value=sr.get((i, s), s), key=f"ren:{k}:{i}:{s}",
                                    label_visibility="collapsed",
                                    help="The name in the legend.")
                if new != s:
                    renamed.append([i, s, new])
            if pe:
                edits[str(i)] = pe
    r.update(panels=edits, hidden_series=hidden, rename=renamed, hidden_panels=hid_panels)
    return r


def page(run: Path) -> None:
    from tarang import figures as figs
    from tarang.gui import figure_notes as fn
    st.subheader("Edit a figure")
    st.caption("Change how a figure looks (colours, limits, the series shown, labels, size) "
               "with a live preview, then save it to figures_edited/ with a recipe of every "
               "change. The numbers never change, nothing is simulated, and the figure as "
               "drawn is kept as it is. The report uses the edited version.")
    groups = editable(run)
    if not groups:
        st.info("No figures to edit yet: run a stage first (figures are kept for editing from "
                "TARANG v0.2.0 on).")
        return
    a, b = st.columns([1, 2])
    g = a.selectbox("Stage", range(len(groups)), format_func=lambda j: groups[j][0],
                    key=f"ed_group:{run}", help="The step whose figures to edit.")
    figs_g = groups[g][1]
    j = b.selectbox("Figure", range(len(figs_g)),
                    format_func=lambda m: f"{fn.note(figs_g[m].name)[0]} · {figs_g[m].name}",
                    key=f"ed_fig:{run}:{g}", help="One of this step's figures.")
    fig = figs_g[j]
    src = figs.source_of(fig)
    try:
        kept = figs.load_kept(src)
    except figs.RecipeError as err:
        st.error(str(err))
        return
    import matplotlib.pyplot as plt
    panels = figs.list_panels(kept)
    plt.close(kept)
    saved = _saved(fig)
    left, right = st.columns([1, 1.25])
    with left:
        st.image(str(fig), caption="As drawn", width=320)
        recipe = _controls(fig, panels, saved)
    with right:
        st.markdown("**Preview**")
        ok = True
        try:
            st.image(figs.render(src, recipe), width="stretch")
        except figs.RecipeError as err:
            ok = False
            st.error(f"Not applied: {err}")
        target = figs.edited_path(fig)
        c1, c2 = st.columns(2)
        if c1.button("Save edited figure", type="primary", disabled=not ok, key=f"ed_save:{fig}",
                     help=f"Writes {figs.EDIT_FOLDER}/{fig.stem}.png (and the other files "
                          f"chosen) and {fig.stem}{figs.RECIPE_SUFFIX}."):
            try:
                files = figs.edit(src, recipe)
                st.success("Saved: " + ", ".join(f.name for f in files))
            except figs.RecipeError as err:
                st.error(str(err))
        rec = target.with_name(fig.stem + figs.RECIPE_SUFFIX)
        if rec.exists():
            st.download_button("Recipe (JSON)", rec.read_bytes(), file_name=rec.name,
                               key=f"ed_rec:{fig}")
            if c2.button("Remove the edited version", key=f"ed_del:{fig}",
                         help="Deletes the edited files and the recipe; the report goes back "
                              "to the figure as drawn."):
                for f in target.parent.glob(fig.stem + ".*"):
                    f.unlink(missing_ok=True)
                rec.unlink(missing_ok=True)
                st.success("Removed.")
    st.divider()
    n = len(figs.recipes(run))
    if st.button(f"Re-apply saved edits ({n})", disabled=not n, key=f"ed_reapply:{run}",
                 help="After a stage ran again: every edited figure drawn again from its new "
                      "kept figure, with the same recipe."):
        notes: list = []
        with st.spinner("Redrawing…"):
            figs.reapply(run, notes=notes)
        st.success(f"{n - len(notes)} of {n} edited figures drawn again.")
        for m in notes:
            st.warning(m)
