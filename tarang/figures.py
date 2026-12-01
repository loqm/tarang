"""Saving figures for papers: every figure with its numbers.

``save(fig, path)`` writes the figure in each format of ``SETTINGS["formats"]`` (png at
``SETTINGS["dpi"]``; pdf and svg keep text as text) and, with ``SETTINGS["data"]``, two
files next to it so the figure can be redrawn in any plotting program:

* ``<name>_data.csv``: every plotted line, point set, bar set and error bar, one row per
  point, in long form: ``panel, series, kind, x, y, z, lo, hi`` (``panel`` counts the plot
  panels from 0, left to right and top to bottom; ``kind`` is line, points, bars, errorbar,
  hline or vline). Values are in the units of the axis labels, which are in the JSON.
* ``<name>_meta.json``: the axis labels, scales and limits of each panel, the series names,
  the package versions, the time, and whatever the caller adds (the settings that made it).
  Maps and images (2-D arrays) go to ``<name>_data.npz`` (x, y, z per panel), listed here.

``SETTINGS["styles"]``: the styles written besides the screen figure, any of (``STYLE_SPECS``):

* ``"screen"``: as drawn (``figures/``).
* ``"paper"``: IEEE column widths, 3.5 in for one column of panels and 7.16 in otherwise,
  text 7-9 pt by role, lines and markers scaled to that size, lines told apart by their dash
  where their colours would print as the same grey, titles and notes moved to the caption in
  the JSON, panel letters (a), (b), ..., legends kept off the data (``figures_paper/``).
* ``"custom"``: the paper rules at your journal's widths (``SETTINGS["widths"]``: one and
  two columns, inches; ``figures_custom/``).
* ``"slides"``: 6 in for one panel column and 12 in otherwise (a 16:9 slide is 13.3 in),
  text 13-18 pt, thick lines, titles kept on the panels (``figures_slides/``).

The screen figure is always written (the GUI and the report show it); each ticked style is
drawn from a copy of it into its own folder. ``SETTINGS["style"]`` is the first of them
(``"screen"`` when none), kept for code that reads one style.

Every figure is also kept as drawn, before any styling (``<name>_fig.pickle`` beside the
screen figure), so ``restyle`` can redraw a whole run in other styles later from the same
data, and ``edit`` can redraw one figure with a recipe of changes to how it looks (colours,
limits, series shown, labels, size: ``Recipe``), both with no simulation.

The settings travel to the dispersion-mapping tools, which run as separate processes,
through the environment variables ``TARANG_FIGURE_FORMATS``, ``TARANG_FIGURE_DPI``,
``TARANG_FIGURE_STYLES`` (``TARANG_FIGURE_STYLE``, one style, is still read),
``TARANG_FIGURE_WIDTHS`` and ``TARANG_FIGURE_DATA``.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import math
import os
import platform
from pathlib import Path
from typing import Optional

STYLES = ("screen", "paper", "custom", "slides")
FORMATS = ("png", "pdf", "svg")
#: IEEE (and Optica) column widths: one column 3.5 in (88.9 mm), two columns 7.16 in (181.9 mm)
ONE_COLUMN_IN, TWO_COLUMN_IN, MAX_HEIGHT_IN = 3.5, 7.16, 9.0

#: rcParams of the paper style (applied before drawing)
PAPER_RC = {"font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "legend.fontsize": 7.5,
            "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "lines.linewidth": 1.2,
            "lines.markersize": 4, "axes.linewidth": 0.8, "xtick.major.width": 0.8,
            "ytick.major.width": 0.8, "legend.frameon": False}


def _env_list(name: str, default: list[str]) -> list[str]:
    v = os.environ.get(name, "")
    return [x.strip().lower() for x in v.split(",") if x.strip()] or default


def _env_widths() -> tuple[float, float]:
    try:
        a, b = (float(x) for x in os.environ.get("TARANG_FIGURE_WIDTHS", "").split(","))
        return a, b
    except ValueError:
        return ONE_COLUMN_IN, TWO_COLUMN_IN


def _env_styles() -> list[str]:
    """The styles besides the screen figure: TARANG_FIGURE_STYLES (a list), else the older
    TARANG_FIGURE_STYLE (one style)."""
    many = _env_list("TARANG_FIGURE_STYLES", [])
    if not many:
        one = (os.environ.get("TARANG_FIGURE_STYLE", "screen") or "screen").strip().lower()
        many = [one]
    return [s for s in dict.fromkeys(many) if s in STYLES and s != "screen"]


SETTINGS: dict = {
    "formats": _env_list("TARANG_FIGURE_FORMATS", ["png"]),
    "dpi": int(os.environ.get("TARANG_FIGURE_DPI", "0") or 0) or 300,
    "styles": _env_styles(),
    "data": os.environ.get("TARANG_FIGURE_DATA", "1") != "0",
    "widths": _env_widths(),
}
SETTINGS["style"] = SETTINGS["styles"][0] if SETTINGS["styles"] else "screen"

#: text sizes by role in the paper style (pt): IEEE asks for 8-10 pt in figures; ticks and
#: legends may go to 7 pt where a panel is crowded
PAPER_FONTS = {"tick": (7.0, 8.0), "label": (8.0, 9.0), "legend": (7.0, 8.0),
               "letter": (9.0, 9.0), "text": (7.0, 8.5)}
SLIDE_FONTS = {"tick": (14.0, 16.0), "label": (16.0, 18.0), "legend": (13.0, 15.0),
               "letter": (18.0, 18.0), "text": (13.0, 16.0)}

#: what each style does (screen: nothing). widths: one / several panel columns (in);
#: fonts by role (pt); line widths and marker sizes (pt); letters: (a), (b), ...;
#: caption: long titles and notes go to the caption; dashes: greyscale-safe dashes
STYLE_SPECS = {
    "paper": dict(widths=(ONE_COLUMN_IN, TWO_COLUMN_IN), max_height=MAX_HEIGHT_IN,
                  fonts=PAPER_FONTS, lines=(0.6, 1.5), markers=(2.0, 5.0), letters=True,
                  caption=True, dashes=True, folder="figures_paper"),
    "custom": dict(widths=None, max_height=MAX_HEIGHT_IN, fonts=PAPER_FONTS, lines=(0.6, 1.5),
                   markers=(2.0, 5.0), letters=True, caption=True, dashes=True,
                   folder="figures_custom"),
    "slides": dict(widths=(6.0, 12.0), max_height=6.5, fonts=SLIDE_FONTS, lines=(2.0, 3.5),
                   markers=(5.0, 9.0), letters=False, caption=False, dashes=False,
                   folder="figures_slides"),
}
STYLE_LABELS = {"screen": "Screen (as drawn)", "paper": "Paper, IEEE (3.5 / 7.16 in)",
                "custom": "Paper, your journal's widths", "slides": "Slides (16:9, large text)"}


def spec(style: Optional[str] = None) -> Optional[dict]:
    """The rules of a style (None for screen), with the custom style's widths filled in."""
    st = style or SETTINGS["style"]
    if st == "screen":
        return None
    sp = dict(STYLE_SPECS[st])
    if st == "custom":
        sp["widths"] = tuple(SETTINGS["widths"])
    return sp


def normalise_styles(styles) -> list[str]:
    """The styles to draw besides the screen figure, in ``STYLES`` order, without repeats:
    'paper' -> ['paper']; ['screen', 'slides', 'paper'] -> ['paper', 'slides']. Raises for an
    unknown style."""
    if isinstance(styles, str):
        styles = [styles]
    got = [str(s).strip().lower() for s in (styles or [])]
    bad = sorted(set(got) - set(STYLES))
    if bad:
        raise ValueError(f"unknown figure style(s) {bad}; use {', '.join(STYLES)}")
    return [s for s in STYLES if s in got and s != "screen"]


def configure(formats=None, dpi=None, style=None, data=None, widths=None,
              styles=None) -> None:
    """Set what ``save`` writes (``env()`` hands it to the tools this process starts).
    ``styles``: the styles drawn besides the screen figure (a list); ``style``: one style,
    as before (the same as ``styles=[style]``)."""
    if formats:
        fm = [str(f).lower().lstrip(".") for f in formats]
        bad = set(fm) - set(FORMATS)
        if bad:
            raise ValueError(f"unknown figure format(s) {sorted(bad)}; use png, pdf, svg")
        SETTINGS["formats"] = fm
    if dpi:
        SETTINGS["dpi"] = int(dpi)
    if style is not None and styles is None:
        if style not in STYLES:
            raise ValueError(f"unknown figure style {style!r}; use one of {', '.join(STYLES)}")
        styles = [style]
    if styles is not None:
        SETTINGS["styles"] = normalise_styles(styles)
        SETTINGS["style"] = SETTINGS["styles"][0] if SETTINGS["styles"] else "screen"
    if data is not None:
        SETTINGS["data"] = bool(data)
    if widths is not None:
        a, b = (float(x) for x in widths)
        if not (1.0 <= a <= b <= 20.0):
            raise ValueError(f"figure widths {a}, {b} in: one column from 1 in, two columns "
                             "at least as wide, at most 20 in")
        SETTINGS["widths"] = (a, b)


def env() -> dict:
    """The settings as environment variables, for a tool started as a separate process."""
    return dict(TARANG_FIGURE_FORMATS=",".join(SETTINGS["formats"]),
                TARANG_FIGURE_DPI=str(SETTINGS["dpi"]), TARANG_FIGURE_STYLE=SETTINGS["style"],
                TARANG_FIGURE_STYLES=",".join(SETTINGS["styles"]) or "screen",
                TARANG_FIGURE_WIDTHS=",".join(f"{w:g}" for w in SETTINGS["widths"]),
                TARANG_FIGURE_DATA="1" if SETTINGS["data"] else "0")


def apply_style(plt) -> None:
    """Put the paper style's sizes into matplotlib (call before drawing)."""
    if SETTINGS["style"] in ("paper", "custom"):
        plt.rcParams.update(PAPER_RC)


# ----------------------------------------------------------------------- extraction
def _panels(fig) -> list:
    """The plot panels (colour bars left out), left to right, top to bottom."""
    axes = [ax for ax in fig.axes if ax.get_visible() and not hasattr(ax, "_colorbar")
            and getattr(ax, "get_label", lambda: "")() != "<colorbar>"]
    # rows: a panel joins a row when its height overlaps every panel of the row by more than
    # half the shorter one (a tall panel beside two short rows belongs to the first)
    def same_row(p, q):
        return min(p.y1, q.y1) - max(p.y0, q.y0) > 0.5 * min(p.height, q.height)
    rows: list[list] = []
    for ax in sorted(axes, key=lambda a: (-round(a.get_position().y1, 3), a.get_position().x0)):
        p = ax.get_position()
        for row in rows:
            if all(same_row(p, a.get_position()) for a in row):
                row.append(ax)
                break
        else:
            rows.append([ax])
    return [ax for row in rows for ax in sorted(row, key=lambda a: round(a.get_position().x0, 3))]


def _num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return ""
    return "" if math.isnan(f) else f"{f:.10g}"           # 10 significant digits


def extract(fig) -> tuple[list[dict], list[dict], dict]:
    """(rows of the CSV, panel descriptions for the JSON, 2-D arrays for the npz)."""
    import numpy as np
    from matplotlib.collections import PathCollection, QuadMesh
    from matplotlib.container import BarContainer, ErrorbarContainer
    from matplotlib.image import AxesImage

    rows: list[dict] = []
    panels: list[dict] = []
    grids: dict = {}

    def add(p, series, kind, xs, ys, zs=None, lo=None, hi=None):
        n = len(xs)
        for k in range(n):
            rows.append(dict(panel=p, series=series, kind=kind, x=_num(xs[k]), y=_num(ys[k]),
                             z=_num(zs[k]) if zs is not None else "",
                             lo=_num(lo[k]) if lo is not None else "",
                             hi=_num(hi[k]) if hi is not None else ""))

    for p, ax in enumerate(_panels(fig)):
        names: list[str] = []
        in_err: set = set()
        for c in ax.containers:
            if isinstance(c, ErrorbarContainer):
                line, _caps, bars = c.lines
                if line is not None:
                    in_err.add(id(line))
                label = c.get_label()
                label = label if label and not label.startswith("_") else f"errorbar {len(names)}"
                names.append(label)
                xs = np.asarray(line.get_xdata(), float) if line is not None else []
                ys = np.asarray(line.get_ydata(), float) if line is not None else []
                lo = hi = None
                if bars:
                    segs = bars[0].get_segments()
                    if len(segs) == len(xs) and all(abs(s[0][0] - s[1][0]) < 1e-12 for s in segs):
                        lo = [min(s[0][1], s[1][1]) for s in segs]
                        hi = [max(s[0][1], s[1][1]) for s in segs]
                add(p, label, "errorbar", xs, ys, lo=lo, hi=hi)
            elif isinstance(c, BarContainer):
                label = c.get_label()
                label = label if label and not label.startswith("_") else f"bars {len(names)}"
                names.append(label)
                xs = [r.get_x() + r.get_width() / 2 for r in c.patches]
                ys = [r.get_height() for r in c.patches]
                add(p, label, "bars", xs, ys)
        for j, line in enumerate(ax.get_lines()):
            if id(line) in in_err or not line.get_visible():
                continue
            xs, ys = line.get_xdata(), line.get_ydata()
            try:
                xs, ys = np.asarray(xs, float), np.asarray(ys, float)
            except (TypeError, ValueError):
                continue                                     # dates or text: not numbers
            label = line.get_label()
            label = label if label and not label.startswith("_") else f"line {j}"
            tr = line.get_transform()
            if tr == ax.get_yaxis_transform():               # axhline: y in data units
                add(p, label, "hline", [""], ys[:1])
            elif tr == ax.get_xaxis_transform():             # axvline: x in data units
                add(p, label, "vline", xs[:1], [""])
            elif len(xs):
                add(p, label, "line", xs, ys)
            names.append(label)
        for j, col in enumerate(ax.collections):
            label = col.get_label()
            label = label if label and not label.startswith("_") else f"set {j}"
            if isinstance(col, QuadMesh):
                xy = col.get_coordinates()
                z = np.asarray(col.get_array(), float).reshape(xy.shape[0] - 1, xy.shape[1] - 1)
                xc = 0.25 * (xy[:-1, :-1] + xy[1:, :-1] + xy[:-1, 1:] + xy[1:, 1:])
                grids[f"p{p}_{len(grids)}"] = dict(x=xc[..., 0], y=xc[..., 1], z=z)
                names.append(label + " (map, in the npz)")
            elif isinstance(col, PathCollection):
                off = np.asarray(col.get_offsets(), float)
                if off.ndim != 2 or not len(off):
                    continue
                arr = col.get_array()
                z = np.asarray(arr, float) if arr is not None and len(arr) == len(off) else None
                add(p, label, "points", off[:, 0], off[:, 1], z)
                names.append(label)
        for j, im in enumerate(ax.images):
            if isinstance(im, AxesImage):
                z = np.asarray(im.get_array(), float)
                if z.ndim != 2:
                    continue                                 # an RGB picture, not data
                x0, x1, y0, y1 = im.get_extent()
                ny, nx = z.shape
                xs = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
                ys = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
                if im.origin == "upper":
                    ys = ys[::-1]
                X, Y = np.meshgrid(xs, ys)
                grids[f"p{p}_{len(grids)}"] = dict(x=X, y=Y, z=z)
                names.append(f"image {j} (in the npz)")
        panels.append(dict(panel=p, title=ax.get_title(), xlabel=ax.get_xlabel(),
                           ylabel=ax.get_ylabel(), xscale=ax.get_xscale(),
                           yscale=ax.get_yscale(), xlim=[float(v) for v in ax.get_xlim()],
                           ylim=[float(v) for v in ax.get_ylim()], series=names))
    return rows, panels, grids


def versions() -> dict:
    out = {"python": platform.python_version()}
    for mod in ("tarang", "tidy3d", "numpy", "matplotlib"):
        try:
            out[mod] = __import__(mod).__version__
        except Exception:                                     # noqa: BLE001
            out[mod] = "?"
    return out


def write_data(fig, path: Path, meta: Optional[dict] = None) -> list[Path]:
    """The CSV (and npz) of what ``fig`` plots and its JSON, named after ``path``."""
    import numpy as np
    path = Path(path)
    rows, panels, grids = extract(fig)
    written = []
    csv_path = path.with_name(path.stem + "_data.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["panel", "series", "kind", "x", "y", "z", "lo", "hi"],
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    written.append(csv_path)
    if grids:
        npz = path.with_name(path.stem + "_data.npz")
        np.savez_compressed(npz, **{f"{k}_{c}": v[c] for k, v in grids.items() for c in "xyz"})
        written.append(npz)
    info = dict(figure=path.name, made=dt.datetime.now().isoformat(timespec="seconds"),
                style=SETTINGS["style"], versions=versions(), panels=panels,
                data=[p.name for p in written],
                columns="panel, series, kind (line, points, bars, errorbar, hline, vline), "
                        "x, y, z (colour value of points), lo and hi (error bar ends)",
                **(meta or {}))
    js = path.with_name(path.stem + "_meta.json")
    js.write_text(json.dumps(info, indent=1, default=str), encoding="utf-8")
    written.append(js)
    return written


# --------------------------------------------------------------------------- saving
def paper_size(fig, sp: Optional[dict] = None) -> tuple[float, float]:
    """Width for the style: one column for a single column of panels drawn up to 9 in wide,
    else two columns (IEEE: 3.5 / 7.16 in); the height keeps the figure's proportions."""
    sp = sp or STYLE_SPECS["paper"]
    one, two = sp["widths"]
    xs = {round(ax.get_position().x0, 2) for ax in _panels(fig)}
    w0, h0 = fig.get_size_inches()
    width = one if len(xs) <= 1 and w0 <= 9 else two
    return width, min(sp["max_height"], h0 * width / w0)


def _write(fig, target: Path, notes: Optional[list] = None, **kw) -> Path:
    """Save via a temporary file and swap it in; if the old file is held open by another
    program (e.g. a Windows image viewer), keep it and write <name>_new.<ext>."""
    tmp = target.with_name(target.stem + ".tmp" + target.suffix)
    fig.savefig(tmp, **kw)
    try:
        os.replace(tmp, target)
        return target
    except OSError:
        alt = target.with_name(target.stem + "_new" + target.suffix)
        try:
            os.replace(tmp, alt)
        except OSError:
            tmp.unlink(missing_ok=True)
            raise
        if notes is not None:
            notes.append(f"{target.name} is open in another program; saved as {alt.name}")
        return alt


SHORT_TITLE = 6          # titles up to this many characters stay on the panel (|E|², Ex, TE00)


def keep_title(ax) -> None:
    """Keep this panel's title on the figure in the paper style (other titles go to the
    caption): for column headings such as |E|², Ex, Ey."""
    ax.title.set_gid("tarang-keep")


def _clamp(v: float, role: str, fonts: Optional[dict] = None) -> float:
    lo, hi = (fonts or PAPER_FONTS)[role]
    return min(hi, max(lo, v))


def _inside(bb, outer, tol=1.5) -> bool:
    return (bb.x0 >= outer.x0 - tol and bb.x1 <= outer.x1 + tol and bb.y0 >= outer.y0 - tol
            and bb.y1 <= outer.y1 + tol)


def _data_points(ax):
    """Display coordinates of what an axes plots (lines, densified; scatter points)."""
    import numpy as np
    pts = []
    for ln in ax.get_lines():
        if not ln.get_visible():
            continue
        try:
            xy = np.asarray(ln.get_xydata(), float)
        except (TypeError, ValueError):
            continue
        xy = xy[np.isfinite(xy).all(axis=1)] if xy.ndim == 2 else xy[:0]
        if len(xy) == 0:
            continue
        if 1 < len(xy) < 400 and ln.get_linestyle() not in ("None", "", " ", "none"):
            t = np.linspace(0, 1, 12)[:-1]
            seg = xy[:-1, None, :] + (xy[1:, None, :] - xy[:-1, None, :]) * t[None, :, None]
            xy = np.vstack([seg.reshape(-1, 2), xy[-1:]])
        pts.append(ln.get_transform().transform(xy))
    from matplotlib.container import BarContainer
    for c in ax.containers:                           # bars: their top edge and middle
        if isinstance(c, BarContainer):
            for r in c.patches:
                x0, y0, w, h = r.get_x(), r.get_y(), r.get_width(), r.get_height()
                xs = x0 + w * np.linspace(0, 1, 7)
                pts.append(r.get_transform().transform(np.r_[
                    np.c_[xs, np.full(7, y0 + h)], np.c_[xs, np.full(7, y0 + h / 2)]]))
    for col in ax.collections:
        off = getattr(col, "get_offsets", lambda: None)()
        if off is not None and len(off) and col.get_visible() and hasattr(col, "get_sizes") \
                and type(col).__name__ == "PathCollection":
            pts.append(col.get_offset_transform().transform(np.asarray(off, float)))
    return np.vstack(pts) if pts else np.zeros((0, 2))


def _clashes(ax, bb, renderer, skip=()) -> int:
    """How many plotted points and panel texts fall inside the box ``bb`` (display units)."""
    import numpy as np
    pts = _data_points(ax)
    n = 0
    if len(pts):
        n += int(np.count_nonzero((pts[:, 0] > bb.x0 + 1) & (pts[:, 0] < bb.x1 - 1)
                                  & (pts[:, 1] > bb.y0 + 1) & (pts[:, 1] < bb.y1 - 1)))
    for t in ax.texts:
        if t in skip or not t.get_visible() or not t.get_text():
            continue
        if t.get_window_extent(renderer).overlaps(bb):
            n += 5
    return n


def _below_offset(ax, renderer) -> float:
    """How far (points) the panel's x tick labels and x label reach below it: a legend put
    that far under the panel stays clear of them whatever the layout does to the panel."""
    pos = tuple(round(v, 3) for v in ax.get_position().bounds)
    twins = [a for a in ax.figure.axes                # a twin axis carries the x labels
             if tuple(round(v, 3) for v in a.get_position().bounds) == pos]
    legs = [a.get_legend() for a in twins if a.get_legend() is not None]
    for leg in legs:
        leg.set_visible(False)
    y0 = min(a.get_tightbbox(renderer, for_layout_only=True).y0 for a in twins)
    for leg in legs:
        leg.set_visible(True)
    return (ax.bbox.y0 - y0) * 72.0 / ax.figure.dpi + 2.0


def _set_loc(leg, loc: str) -> None:
    try:
        leg.set_loc(loc)                                      # matplotlib >= 3.8
    except AttributeError:
        from matplotlib.legend import Legend
        leg._loc = Legend.codes[loc]


def _relegend(ax, leg, ncols, **kw):
    """The same legend made again (its columns are fixed when a legend is made)."""
    return ax.legend(handles=leg.legend_handles, labels=[t.get_text() for t in leg.get_texts()],
                     ncols=ncols, fontsize=leg.get_texts()[0].get_fontsize(),
                     frameon=leg.get_frame_on(), **kw)


def _room(fig, ax) -> float:
    """Width (display units) a legend under ``ax`` may take: the whole figure when the panel
    is alone in its row, else the share of the row between its neighbours' middles."""
    p = ax.get_position()
    row = sorted({round(a.get_position().x0, 3): a for a in _panels(fig)
                  if min(p.y1, a.get_position().y1) - max(p.y0, a.get_position().y0)
                  > 0.5 * min(p.height, a.get_position().height)}.values(),
                 key=lambda a: a.get_position().x0)
    if len(row) <= 1:
        return fig.bbox.width * 0.98
    mids = [0.0] + [0.5 * (a.get_position().x1 + b.get_position().x0)
                    for a, b in zip(row, row[1:])] + [1.0]
    i = next(k for k, a in enumerate(row) if round(a.get_position().x0, 3) == round(p.x0, 3))
    return (mids[i + 1] - mids[i]) * fig.bbox.width


def _tidy_legends(fig, renderer) -> None:
    """A legend drawn on its panel's data moves to the least crowded corner; if every corner
    is crowded it goes under the panel. A legend under a panel that is wider than the whole
    figure is set in one column."""
    for ax in _panels(fig):
        leg = ax.get_legend()
        if leg is None or not leg.get_visible():
            continue
        bb = leg.get_window_extent(renderer)
        if bb.overlaps(ax.bbox) and _clashes(ax, bb, renderer):
            n_best = None
            for loc in ("upper right", "upper left", "lower left", "lower right", "center right",
                        "center left", "upper center", "lower center"):
                _set_loc(leg, loc)
                leg.set_bbox_to_anchor(None)
                c = _clashes(ax, leg.get_window_extent(renderer), renderer)
                if n_best is None or c < n_best[0]:
                    n_best = (c, loc)
                if c == 0:
                    break
            if n_best[0] == 0:
                _set_loc(leg, n_best[1])
            else:                                            # under the panel
                from matplotlib.transforms import offset_copy
                below = offset_copy(ax.transAxes, fig=fig, y=-_below_offset(ax, renderer),
                                    units="points")
                leg = _relegend(ax, leg, min(2, len(leg.get_texts())), loc="upper center",
                                bbox_to_anchor=(0.5, 0.0), bbox_transform=below)
        bb = leg.get_window_extent(renderer)
        if bb.y1 < ax.bbox.y0 + 1:                 # under the panel: clear of its x labels
            from matplotlib.transforms import offset_copy
            anchor = leg.get_bbox_to_anchor()
            xa = ax.transAxes.inverted().transform((anchor.x0 + anchor.width / 2, 0))[0]
            below = offset_copy(ax.transAxes, fig=fig, y=-_below_offset(ax, renderer),
                                units="points")
            ncols = getattr(leg, "_ncols", 1)
            if bb.width > _room(fig, ax) and ncols > 1:
                ncols = 1
            _relegend(ax, leg, ncols, loc="upper center", bbox_to_anchor=(xa, 0.0),
                      bbox_transform=below)


def _tidy_texts(fig, renderer, caption: dict) -> None:
    """Notes set on a panel that spill over its edge get smaller (down to 5.5 pt); if they
    still spill, they go to the caption."""
    for i, ax in enumerate(_panels(fig)):
        box = ax.bbox
        for t in ax.texts:
            if not t.get_visible() or not t.get_text() or t.get_gid() == "tarang-letter":
                continue
            x, y = t.get_transform().transform(t.get_position())
            if not (box.x0 <= x <= box.x1 and box.y0 <= y <= box.y1):
                if len(t.get_text()) > 40:        # a note written beside the panel
                    caption.setdefault(f"note {_letter(i)}", []).append(t.get_text())
                    t.set_visible(False)
                continue                          # a short label placed outside on purpose
            fs = t.get_fontsize()
            while not _inside(t.get_window_extent(renderer), box) and fs > 5.5:
                fs = max(5.5, fs - 0.5)
                t.set_fontsize(fs)
            if not _inside(t.get_window_extent(renderer), box):
                caption.setdefault(f"note {_letter(i)}", []).append(t.get_text())
                t.set_visible(False)


def _letter(i: int) -> str:
    return f"({chr(ord('a') + i)})" if i < 26 else f"({i})"


def to_paper(fig) -> dict:
    """The paper (IEEE) style: ``to_style(fig, "paper")``."""
    return to_style(fig, "paper")


def to_style(fig, style: str = "paper") -> dict:
    """Make a figure drawn for the screen fit a style (``STYLE_SPECS``), and return its caption.

    1. Size: the style's one-column width for one column of panels, two-column width
       otherwise (``paper_size``); lines and markers scaled with it; text by role (paper:
       ticks 7-8 pt, axis labels 8-9 pt, legends 7-8 pt, other text 7-8.5 pt).
    2. Caption: the figure title, panel titles longer than ``SHORT_TITLE`` characters (unless
       ``keep_title``) and notes written on the figure go to the caption (returned, for the
       JSON); panels get letters (a), (b), ... when there are several, so the caption can
       name them. Dense in-cell annotations of maps (more than 15 texts in a panel) are hidden.
    3. Layout: a legend that covers plotted data moves to a free corner, else under its panel;
       a legend under a panel set in more columns than fit goes to fewer; notes spilling over
       a panel's edge shrink, else go to the caption."""
    from matplotlib.lines import Line2D
    from matplotlib.text import Text
    sp = spec(style)
    if sp is None:
        return {}
    fonts = sp["fonts"]
    w0, _ = fig.get_size_inches()
    w, h = paper_size(fig, sp)
    k = w / w0
    caption: dict = {}
    sup = getattr(fig, "_suptitle", None)
    if sp["caption"]:
        if sup is not None and sup.get_text():
            caption["figure"] = sup.get_text()
            sup.set_visible(False)
        notes = [t for t in fig.texts if t is not sup and t.get_visible() and t.get_text()]
        for t in notes:
            caption.setdefault("notes", []).append(t.get_text())
            t.set_visible(False)
    panels = _panels(fig)
    seen, distinct = set(), []
    for ax in panels:                                  # twin axes share one letter
        key = tuple(round(v, 3) for v in ax.get_position().bounds)
        if key not in seen:
            seen.add(key)
            distinct.append(ax)
    lettered = len(distinct) > 1 and sp["letters"]
    for i, ax in enumerate(distinct):
        twins = [a for a in panels if tuple(round(v, 3) for v in a.get_position().bounds)
                 == tuple(round(v, 3) for v in ax.get_position().bounds)]
        for a in twins:
            title = a.get_title()
            if sp["caption"] and title and (a.title.get_gid() != "tarang-keep"
                          and (len(title) > SHORT_TITLE or "\n" in title)):
                caption[_letter(i) if lettered else "panel"] = title
                a.set_title("")
            if len(a.texts) > 15:
                for t in a.texts:
                    t.set_visible(False)
        if lettered:
            ax.annotate(_letter(i), xy=(0, 1), xycoords="axes fraction", xytext=(-2, 4),
                        textcoords="offset points", ha="right", va="bottom",
                        fontweight="bold", gid="tarang-letter", annotation_clip=False)
    # legends already under a panel: at most 2 columns, moved down clear of the smaller labels
    below = []
    for ax in panels:
        leg = ax.get_legend()
        if leg is None:
            continue
        try:
            bb = leg.get_bbox_to_anchor()
            xa, ya = ax.transAxes.inverted().transform((bb.x0 + bb.width / 2, bb.y0))
        except Exception:                                     # noqa: BLE001
            continue
        if ya < -0.01:          # not a rounding error of a legend anchored to its panel
            below.append((ax, leg, xa, ya))
    fig.set_size_inches(w, h)
    for ax, leg, xa, ya in below:
        if getattr(leg, "_ncols", 1) > 2:
            leg = _relegend(ax, leg, 2, loc=leg._loc)
        leg.set_bbox_to_anchor((xa, ya - 0.10), transform=ax.transAxes)   # refined below
    # text sizes by role
    special: dict = {}
    for ax in fig.axes:
        for t in [ax.xaxis.label, ax.yaxis.label]:
            special[id(t)] = "label"
        for t in ax.get_xticklabels() + ax.get_yticklabels() + \
                [ax.xaxis.get_offset_text(), ax.yaxis.get_offset_text()]:
            special[id(t)] = "tick"
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts() + [leg.get_title()]:
                special[id(t)] = "legend"
        for t in ax.texts:
            if t.get_gid() == "tarang-letter":
                special[id(t)] = "letter"
    for ax in fig.axes:
        fs = ax.xaxis.get_ticklabels()[0].get_fontsize() if ax.xaxis.get_ticklabels() else 8
        ax.tick_params(labelsize=_clamp(fs * k, "tick", fonts))
    for t in fig.findobj(Text):
        if t.get_visible() and t.get_text():
            t.set_fontsize(_clamp(t.get_fontsize() * k, special.get(id(t), "text"), fonts))
    (l0, l1), (m0, m1) = sp["lines"], sp["markers"]
    for ln in fig.findobj(Line2D):
        ln.set_linewidth(min(l1, max(l0, ln.get_linewidth() * k)))
        ln.set_markersize(min(m1, max(m0, ln.get_markersize() * k)))
    if sp["dashes"]:
        for ax in panels:
            greyscale_dashes(ax)
    # layout checks on the drawn figure: legends first (moving one changes the layout), then
    # the notes, measured against the panels as they will be saved
    _layout(fig)
    try:
        _tidy_legends(fig, fig.canvas.get_renderer())
    except Exception:                                         # noqa: BLE001
        pass                    # a figure the checks cannot read keeps its own layout
    _layout(fig)
    try:
        _tidy_texts(fig, fig.canvas.get_renderer(), caption)
    except Exception:                                         # noqa: BLE001
        pass
    try:
        if _fit_texts(fig, fig.canvas.get_renderer(), fonts):
            _layout(fig)
    except Exception:                                         # noqa: BLE001
        pass
    return caption


#: luminance difference (0-1) below which two line colours print as the same grey
GREY_STEP = 0.15
DASHES = ["-", "--", ":", "-.", (0, (5, 1, 1, 1, 1, 1)), (0, (1, 3)), (0, (8, 2))]


def luminance(color) -> float:
    """Relative luminance (0 black, 1 white; ITU-R BT.709 on linearised sRGB) of a
    matplotlib colour: the grey it prints as."""
    from matplotlib.colors import to_rgb

    def lin(c):
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = (lin(c) for c in to_rgb(color))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def _grey_groups(ax):
    """The panel's labelled solid lines grouped by colour, in drawing order:
    [(colour, [lines])]."""
    from matplotlib.colors import to_hex
    groups: dict = {}
    for ln in ax.get_lines():
        lab = ln.get_label() or ""
        if (not ln.get_visible() or lab.startswith("_") or len(ln.get_xdata()) < 2
                or ln.get_linestyle() in ("None", "", " ", "none")):
            continue
        groups.setdefault(to_hex(ln.get_color()), []).append(ln)
    return list(groups.items())


def grey_clashes(ax) -> list[tuple[str, str]]:
    """Pairs of labelled line colours in a panel that print as the same grey and are drawn
    with the same dash: a reader of a greyscale print cannot tell them apart."""
    g = _grey_groups(ax)
    out = []
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            (ci, li), (cj, lj) = g[i], g[j]
            same_dash = {str(x.get_linestyle()) for x in li} & {str(x.get_linestyle()) for x in lj}
            if same_dash and abs(luminance(ci) - luminance(cj)) < GREY_STEP:
                out.append((ci, cj))
    return out



def patch_grey_clashes(ax) -> list[tuple[str, str]]:
    """Pairs of filled legend keys (map regions) in a panel that print as the same grey and
    have the same hatch: a reader of a greyscale print cannot tell the regions apart."""
    from matplotlib.patches import Patch
    leg = ax.get_legend()
    if leg is None:
        return []
    keys = [(t.get_text(), luminance(h.get_facecolor()), h.get_hatch() or "")
            for h, t in zip(leg.legend_handles, leg.get_texts())
            if isinstance(h, Patch) and h.get_facecolor()[3] > 0]
    return [(a[0], b[0]) for i, a in enumerate(keys) for b in keys[i + 1:]
            if a[2] == b[2] and abs(a[1] - b[1]) < GREY_STEP]

def greyscale_dashes(ax) -> None:
    """Where a panel's labelled solid lines have colours that print as nearly the same grey,
    give each colour its own dash (in drawing order: solid, dashed, dotted, ...), its legend
    entry too. Panels whose colours are already distinct in grey keep their look."""
    if not grey_clashes(ax):
        return
    style = {}
    for k, (col, lines) in enumerate(_grey_groups(ax)):
        if all(str(ln.get_linestyle()) == "-" for ln in lines):
            style[col] = DASHES[k % len(DASHES)]
            for ln in lines:
                ln.set_linestyle(style[col])
    leg = ax.get_legend()
    if leg is not None:
        from matplotlib.colors import to_hex
        for h in leg.legend_handles:
            try:
                c = to_hex(h.get_color())
            except Exception:                                 # noqa: BLE001
                continue
            if c in style and hasattr(h, "set_linestyle"):
                h.set_linestyle(style[c])


def _fit_texts(fig, renderer, fonts: Optional[dict] = None) -> bool:
    """Make axis labels and titles fit: an axis label longer than its panel's side (a colour
    bar's label in the large slide text) gets smaller, but not below the style's tick size; a
    panel title wider than the figure is wrapped onto two lines, then made smaller, but not
    below the style's smallest text. Returns whether anything changed."""
    import textwrap
    fonts = fonts or PAPER_FONTS
    changed = False
    fig_w = fig.get_window_extent(renderer).width
    for ax in fig.axes:
        box = ax.get_window_extent(renderer)
        for t, room in ((ax.yaxis.label, box.height), (ax.xaxis.label, box.width)):
            if not (t.get_visible() and t.get_text()):
                continue
            fs0 = fs = t.get_fontsize()
            ext = t.get_window_extent(renderer)
            while max(ext.width, ext.height) > room * 1.02 and fs > fonts["tick"][0]:
                fs = max(fonts["tick"][0], fs * 0.92)
                t.set_fontsize(fs)
                ext = t.get_window_extent(renderer)
            changed |= fs != fs0
        t = ax.title
        if t.get_visible() and t.get_text() and t.get_window_extent(renderer).width > fig_w:
            if "\n" not in t.get_text():
                t.set_text(textwrap.fill(t.get_text(), max(12, len(t.get_text()) // 2 + 4)))
            fs = t.get_fontsize()
            while t.get_window_extent(renderer).width > fig_w and fs > fonts["text"][0]:
                fs = max(fonts["text"][0], fs * 0.92)
                t.set_fontsize(fs)
            changed = True
    return changed


def _layout(fig) -> None:
    try:
        fig.tight_layout()
    except Exception:                                         # noqa: BLE001
        pass


def paper_path(path: Path, style: str = "paper") -> Path:
    """Where a style writes: ``figures_<style>/`` instead of ``figures/`` (the paper style:
    ``figures_paper/``), so the screen figures (shown by the GUI and the report) are kept. A
    path outside a ``figures`` folder gets a ``<style>/`` folder beside the file."""
    folder = STYLE_SPECS[style]["folder"]
    parts = list(Path(path).parts)
    for i in range(len(parts) - 1, -1, -1):
        if parts[i] == "figures":
            parts[i] = folder
            return Path(*parts)
    if style == "paper":
        return Path(path)                     # as before (the dispersion tools' own folders)
    return Path(path).parent / style / Path(path).name


SOURCE_SUFFIX = "_fig.pickle"
MAX_SOURCE_BYTES = 40_000_000


def keep_source(fig, path: Path) -> Optional[Path]:
    """The figure as drawn, before any style (``<name>_fig.pickle`` beside the screen
    figure): what ``restyle`` redraws from. None when it cannot be pickled or is too large
    (a figure with a huge raster)."""
    import pickle
    src = Path(path).with_name(Path(path).stem + SOURCE_SUFFIX)
    try:
        blob = pickle.dumps(fig)
    except Exception:                                         # noqa: BLE001
        _fix_tick_functions(fig)        # e.g. Tidy3D's plots label ticks with a local lambda
        try:
            blob = pickle.dumps(fig)
        except Exception:                                     # noqa: BLE001
            return None
    if len(blob) > MAX_SOURCE_BYTES:
        return None
    src.parent.mkdir(parents=True, exist_ok=True)
    tmp = src.with_suffix(".tmp")
    tmp.write_bytes(blob)
    os.replace(tmp, src)
    return src


def _fix_tick_functions(fig) -> None:
    """Tick labels made by a function that cannot be pickled: fixed to the labels as drawn."""
    from matplotlib.ticker import FixedFormatter, FixedLocator, FuncFormatter
    try:
        fig.canvas.draw()
    except Exception:                                         # noqa: BLE001
        return
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if isinstance(axis.get_major_formatter(), FuncFormatter):
                ticks = list(axis.get_majorticklocs())
                labels = [t.get_text() for t in axis.get_majorticklabels()]
                axis.set_major_locator(FixedLocator(ticks))
                axis.set_major_formatter(FixedFormatter(labels))
            if isinstance(axis.get_minor_formatter(), FuncFormatter):
                from matplotlib.ticker import NullFormatter
                axis.set_minor_formatter(NullFormatter())


def sources(root: Path) -> list[Path]:
    """Every kept figure under ``root`` (outside the styled folders)."""
    styled = {sp["folder"] for sp in STYLE_SPECS.values()} | set(STYLES)
    return sorted(p for p in Path(root).rglob("*" + SOURCE_SUFFIX)
                  if not styled & set(p.relative_to(root).parts[:-1]))


def restyle(root: Path, style, formats=None, dpi=None, widths=None,
            notes: Optional[list] = None) -> list[Path]:
    """Redraw every figure kept under ``root`` in ``style`` (no simulation: from the figures
    as drawn, with the same numbers); returns the files written (one png per figure and
    style). ``style`` may be a list of styles: each goes to its own folder. ``screen`` redraws
    the screen figures themselves. The kept figures are pickles, and loading a pickle runs
    code: use it on folders you made yourself."""
    if not isinstance(style, str):
        out: list[Path] = []
        for s in list(dict.fromkeys(style)):
            out += restyle(root, s, formats=formats, dpi=dpi, widths=widths, notes=notes)
        return out
    import pickle
    import matplotlib.pyplot as plt
    if style not in STYLES:
        raise ValueError(f"unknown figure style {style!r}; use one of {', '.join(STYLES)}")
    old = dict(SETTINGS)
    configure(formats=formats, dpi=dpi, widths=widths,
              styles=[] if style == "screen" else [style])
    out = []
    try:
        for src in sources(root):
            try:
                fig = pickle.loads(src.read_bytes())
            except Exception as err:                          # noqa: BLE001
                if notes is not None:
                    notes.append(f"{src.name}: not read ({type(err).__name__})")
                continue
            if fig.canvas is None or not hasattr(fig.canvas, "get_renderer"):
                from matplotlib.backends.backend_agg import FigureCanvasAgg
                FigureCanvasAgg(fig)
            target = src.with_name(src.name[:-len(SOURCE_SUFFIX)] + ".png")
            try:
                out.append(save(fig, target, notes=notes, keep=False))
            except Exception as err:                          # noqa: BLE001
                if notes is not None:
                    notes.append(f"{target.name}: not drawn ({type(err).__name__}: {err})")
                plt.close(fig)
    finally:
        SETTINGS.clear()
        SETTINGS.update(old)
    return out


def styles_now() -> list[str]:
    """The styles ``save`` draws besides the screen figure. ``SETTINGS["style"]`` wins when
    code set it alone (one style, as before v0.3.0): 'screen' then means none."""
    many = list(SETTINGS.get("styles") or [])
    one = SETTINGS.get("style", "screen")
    if many and many[0] == one:
        return many
    return [] if one == "screen" else [one]


def _write_files(fig, path: Path, meta, notes, style: str) -> Path:
    """Every format of ``fig`` at ``path`` (and its numbers, with the data on); the png."""
    out = None
    for fmt in SETTINGS["formats"]:
        target = path.with_suffix("." + fmt)
        kw = {"dpi": SETTINGS["dpi"]} if fmt == "png" else {}
        kw.update(bbox_inches="tight", pad_inches=0.03)       # nothing cut off at the edges
        written = _write(fig, target, notes, **kw)
        if fmt == "png" or out is None:
            out = written
    if SETTINGS["data"]:
        old = SETTINGS.get("style")
        SETTINGS["style"] = style                             # recorded in the JSON
        try:
            write_data(fig, path, meta)
        except Exception as err:                              # noqa: BLE001
            if notes is not None:
                notes.append(f"numbers of {path.name} not saved: {type(err).__name__}: {err}")
        finally:
            SETTINGS["style"] = old
    return out


def save(fig, path: Path, meta: Optional[dict] = None, notes: Optional[list] = None,
         close: bool = True, layout: bool = True, keep: bool = True) -> Path:
    """Write ``fig`` in every format (and its data); returns the png path (or the first).

    With styles ticked (``styles_now``), the screen figure is written too (with ``keep``:
    the GUI and the report show it) and each style is drawn into its own folder
    (``paper_path``) from a copy of the figure as drawn, so the styles do not affect each
    other. ``layout=False`` keeps the figure's own layout (a style always re-lays it out after
    resizing). ``keep``: also keep the figure as drawn (``keep_source``, with the data on)."""
    import pickle
    path = Path(path)
    styles = styles_now()
    blob = None
    if keep and SETTINGS["data"]:
        if not layout:
            fig._tarang_layout = False                        # restyle keeps it as well
        keep_source(fig, path)
    if getattr(fig, "_tarang_layout", True) is False:
        layout = False
    if len(styles) > 1:
        try:
            blob = pickle.dumps(fig)              # each style starts from the figure as drawn
        except Exception:                                     # noqa: BLE001
            _fix_tick_functions(fig)
            try:
                blob = pickle.dumps(fig)
            except Exception:                                 # noqa: BLE001
                styles = styles[:1]
                if notes is not None:
                    notes.append(f"{path.name}: cannot be copied, so drawn in the "
                                 f"{styles[0]} style only")
    out = None
    if not styles or keep:                   # the screen figure: the GUI and the report show it
        if styles:
            screen = path.with_suffix(".png")
            screen.parent.mkdir(parents=True, exist_ok=True)
            if layout:
                _layout(fig)
            out = _write(fig, screen, notes, dpi=SETTINGS["dpi"], bbox_inches="tight",
                         pad_inches=0.03)
            if SETTINGS["data"]:             # its numbers beside it, as for the screen style
                old = SETTINGS.get("style")
                SETTINGS["style"] = "screen"
                try:
                    write_data(fig, path, meta)
                except Exception as err:                      # noqa: BLE001
                    if notes is not None:
                        notes.append(f"numbers of {path.name} not saved: "
                                     f"{type(err).__name__}: {err}")
                finally:
                    SETTINGS["style"] = old
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            if layout:
                _layout(fig)
            out = _write_files(fig, path, meta, notes, "screen")
    for i, style in enumerate(styles):
        f = fig if (blob is None or i == len(styles) - 1) else pickle.loads(blob)
        if f.canvas is None or not hasattr(f.canvas, "get_renderer"):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            FigureCanvasAgg(f)
        target = paper_path(path, style)
        target.parent.mkdir(parents=True, exist_ok=True)
        caption = to_style(f, style)
        m = dict(meta or {}, caption=caption) if caption else meta
        written = _write_files(f, target, m, notes, style)
        if i == 0:
            out = written                    # as before v0.3.0: the (first) styled figure
        if f is not fig:
            import matplotlib.pyplot as plt
            plt.close(f)
    if close:
        import matplotlib.pyplot as plt
        plt.close(fig)
    return out


# ---------------------------------------------------------------------------- editing
#: line palettes the editor offers ("" keeps the figure's own colours)
PALETTES = {
    "tarang": ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2",
               "#7f7f7f"],
    "colour-blind safe": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                          "#F0E442", "#000000"],                      # Okabe and Ito (2008)
    "greyscale": ["#000000", "#555555", "#888888", "#aaaaaa", "#333333", "#777777"],
    "tab10": "tab10", "Set1": "Set1", "Dark2": "Dark2",
}
#: colour maps the editor offers for maps and coloured points (RdBu: signed quantities)
CMAPS = ("viridis", "cividis", "magma", "inferno", "plasma", "RdBu", "coolwarm", "Greys")
LEGEND_LOCS = ("best", "upper right", "upper left", "lower left", "lower right", "center right",
               "center left", "upper center", "lower center", "none")
EDIT_FOLDER = "figures_edited"
RECIPE_SUFFIX = "_edit.json"
#: what a panel edit may set
PANEL_KEYS = ("xlim", "ylim", "clim", "xscale", "yscale", "title", "xlabel", "ylabel",
              "legend_loc")


class RecipeError(ValueError):
    """A recipe that cannot be applied, with the reason in words."""


def _recipe_defaults() -> dict:
    return dict(base_style="screen", palette="", cmap="", cmap_reverse=False, panels={},
                hidden_series=[], hidden_panels=[], rename=[], font_scale=1.0, letters=None,
                size_in=None, dpi=None, formats=["png"])


class Recipe(dict):
    """How to redraw one kept figure: only its look, never its numbers.

    * ``base_style``: the style the edits sit on (screen, paper, custom, slides);
    * ``palette``: colours of the named series (a ``PALETTES`` name, "" keeps them;
      unnamed guide lines keep theirs); ``cmap`` and
      ``cmap_reverse``: the colour map of maps and coloured points ("" keeps it);
    * ``panels``: per panel number (as a string, from 0, as in the data CSV): ``xlim``,
      ``ylim``, ``clim`` ([min, max]), ``xscale``/``yscale`` (linear or log), ``title``,
      ``xlabel``, ``ylabel``, ``legend_loc`` (a ``LEGEND_LOCS`` name; "none" hides it);
    * ``hidden_series``: [[panel, series name], ...] drawn invisible and left out of the
      legend; ``hidden_panels``: panel numbers left out; ``rename``: [[panel, old, new], ...]
      legend names;
    * ``font_scale`` (every text x this), ``letters`` (panel letters on/off; None keeps),
      ``size_in`` ([width, height] in inches; None keeps), ``dpi`` (png; None: the design's),
      ``formats`` (png, pdf, svg).

    Saved as ``<name>_edit.json`` beside the edited figure (``save_recipe``), with the kept
    figure it came from, so the same edits can be applied again after the stage runs again
    (``reapply``)."""

    def __init__(self, *args, **kw):
        super().__init__(_recipe_defaults())
        self.update(*args, **kw)

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError as e:
            raise AttributeError(k) from e


def _finite_pair(v, what: str) -> list[float]:
    try:
        a, b = (float(x) for x in v)
    except (TypeError, ValueError):
        raise RecipeError(f"{what}: give two numbers [min, max], not {v!r}") from None
    if not (math.isfinite(a) and math.isfinite(b)):
        raise RecipeError(f"{what}: {a:g}, {b:g} is not finite")
    if not a < b:
        raise RecipeError(f"{what}: the minimum {a:g} must be below the maximum {b:g}")
    return [a, b]


def validate_recipe(recipe) -> "Recipe":
    """The recipe checked and with defaults filled in; ``RecipeError`` names the first
    problem (limits finite with min < max, a log scale only with positive limits, known
    palette, colour map, legend place, formats and style, sensible size and dpi)."""
    r = Recipe(recipe or {})
    unknown = set(r) - set(_recipe_defaults()) - {"source", "made", "versions", "hidden",
                                                   "note"}
    if unknown:
        raise RecipeError(f"unknown recipe field(s) {sorted(unknown)}")
    if r.base_style not in STYLES:
        raise RecipeError(f"base_style {r.base_style!r}: one of {', '.join(STYLES)}")
    if r.palette and r.palette not in PALETTES:
        raise RecipeError(f"palette {r.palette!r}: one of {', '.join(PALETTES)}")
    if r.cmap:
        import matplotlib
        if r.cmap not in matplotlib.colormaps:
            raise RecipeError(f"colour map {r.cmap!r} is not a matplotlib colour map")
    fm = [str(f).lower().lstrip(".") for f in (r.formats or ["png"])]
    if set(fm) - set(FORMATS) or not fm:
        raise RecipeError(f"formats {r.formats!r}: any of {', '.join(FORMATS)}")
    r["formats"] = fm
    if r.dpi is not None and not (50 <= int(r.dpi) <= 1200):
        raise RecipeError(f"dpi {r.dpi}: 50 to 1200")
    if r.size_in is not None:
        try:
            w, h = (float(x) for x in r.size_in)
        except (TypeError, ValueError):
            raise RecipeError(f"size_in: [width, height] in inches, not {r.size_in!r}") from None
        if not (1.0 <= w <= 20.0 and 0.8 <= h <= 20.0):
            raise RecipeError(f"size_in {w:g} x {h:g} in: width 1-20 in, height 0.8-20 in")
        r["size_in"] = [w, h]
    if not (0.4 <= float(r.font_scale) <= 3.0):
        raise RecipeError(f"font_scale {r.font_scale}: 0.4 to 3")
    panels = {}
    for k, pe in dict(r.panels or {}).items():
        try:
            i = int(k)
        except (TypeError, ValueError):
            raise RecipeError(f"panels: {k!r} is not a panel number") from None
        pe = dict(pe or {})
        bad = set(pe) - set(PANEL_KEYS)
        if bad:
            raise RecipeError(f"panel {i}: unknown edit(s) {sorted(bad)}")
        for lim in ("xlim", "ylim", "clim"):
            if pe.get(lim) is not None:
                pe[lim] = _finite_pair(pe[lim], f"panel {i} {lim}")
        for ax in "xy":
            sc = pe.get(f"{ax}scale")
            if sc is not None and sc not in ("linear", "log"):
                raise RecipeError(f"panel {i} {ax}scale {sc!r}: linear or log")
            if sc == "log" and pe.get(f"{ax}lim") is not None and pe[f"{ax}lim"][0] <= 0:
                raise RecipeError(f"panel {i}: a log {ax} axis needs positive limits, not "
                                  f"{pe[f'{ax}lim'][0]:g}")
        if pe.get("legend_loc") is not None and pe["legend_loc"] not in LEGEND_LOCS:
            raise RecipeError(f"panel {i} legend_loc {pe['legend_loc']!r}: one of "
                              f"{', '.join(LEGEND_LOCS)}")
        panels[str(i)] = pe
    r["panels"] = panels
    try:
        r["hidden_series"] = [[int(a), str(b)] for a, b in (r.hidden_series or [])]
        r["rename"] = [[int(a), str(b), str(c)] for a, b, c in (r.rename or [])]
        r["hidden_panels"] = sorted({int(x) for x in (r.hidden_panels or [])})
    except (TypeError, ValueError):
        raise RecipeError("hidden_series [[panel, name], ...], rename [[panel, old, new], "
                          "...] and hidden_panels [numbers]") from None
    return r


def _series(ax) -> list[tuple[str, list]]:
    """The panel's series as [(name, [artists])], named as in the data CSV (``extract``):
    errorbars, bars, lines, point sets and maps, in that order."""
    from matplotlib.collections import PathCollection, QuadMesh
    from matplotlib.container import BarContainer, ErrorbarContainer
    out: list = []
    in_err: set = set()
    for c in ax.containers:
        if isinstance(c, ErrorbarContainer):
            line, caps, bars = c.lines
            if line is not None:
                in_err.add(id(line))
            lab = c.get_label()
            lab = lab if lab and not lab.startswith("_") else f"errorbar {len(out)}"
            out.append((lab, [a for a in [line, *caps, *bars] if a is not None]))
        elif isinstance(c, BarContainer):
            lab = c.get_label()
            lab = lab if lab and not lab.startswith("_") else f"bars {len(out)}"
            out.append((lab, list(c.patches)))
    for j, line in enumerate(ax.get_lines()):
        if id(line) in in_err:
            continue
        lab = line.get_label()
        out.append((lab if lab and not lab.startswith("_") else f"line {j}", [line]))
    for j, col in enumerate(ax.collections):
        if isinstance(col, (PathCollection, QuadMesh)):
            lab = col.get_label()
            lab = lab if lab and not lab.startswith("_") else f"set {j}"
            out.append((lab + (" (map)" if isinstance(col, QuadMesh) else ""), [col]))
    return out


def _mappables(ax) -> list:
    """Maps, images and coloured point sets of a panel (what a colour map acts on)."""
    from matplotlib.collections import PathCollection, QuadMesh
    out = [im for im in ax.images if getattr(im.get_array(), "ndim", 0) == 2]
    for col in ax.collections:
        if isinstance(col, QuadMesh) or (isinstance(col, PathCollection)
                                          and col.get_array() is not None):
            out.append(col)
    return out


def list_panels(fig) -> list[dict]:
    """What the editor can change, per panel (numbered as in the data CSV): its title,
    labels, limits, scales, colour limits (maps), legend and series."""
    out = []
    for i, ax in enumerate(_panels(fig)):
        maps = _mappables(ax)
        clim = None
        if maps:
            lo, hi = maps[0].get_clim()
            clim = [float(lo), float(hi)] if lo is not None and hi is not None else None
        leg = ax.get_legend()
        out.append(dict(panel=i, title=ax.get_title(), xlabel=ax.get_xlabel(),
                        ylabel=ax.get_ylabel(), xlim=[float(v) for v in ax.get_xlim()],
                        ylim=[float(v) for v in ax.get_ylim()], xscale=ax.get_xscale(),
                        yscale=ax.get_yscale(), clim=clim, has_map=bool(maps),
                        legend=leg is not None,
                        series=[n for n, arts in _series(ax)
                                if any(a.get_visible() for a in arts)]))
    return out


def list_series(fig) -> list[tuple[int, str]]:
    """Every (panel, series name) of a figure, named as in its data CSV."""
    return [(p["panel"], s) for p in list_panels(fig) for s in p["series"]]


def _palette_colours(name: str) -> list:
    import matplotlib
    pal = PALETTES[name]
    if isinstance(pal, str):
        cm = matplotlib.colormaps[pal]
        return [cm(k) for k in range(getattr(cm, "N", 10))]
    return list(pal)


def _rebuild_legend(ax, loc=None) -> None:
    """The panel's legend again with what is shown (hidden series out, new names and colours
    in), where it was, or at ``loc`` ("none" hides it)."""
    leg = ax.get_legend()
    if loc == "none":
        if leg is not None:
            leg.set_visible(False)
        return
    handles, labels = ax.get_legend_handles_labels()       # labels starting "_" are left out
    if not handles:
        if leg is not None:
            leg.set_visible(False)
        return
    kw: dict = {}
    if leg is not None:
        if leg.get_texts():
            kw["fontsize"] = leg.get_texts()[0].get_fontsize()
        kw["frameon"] = leg.get_frame_on()
        kw["ncols"] = getattr(leg, "_ncols", 1)
        if loc is None:
            kw["loc"] = leg._loc
            if getattr(leg, "_bbox_to_anchor", None) is not None:
                # where it was, in the panel's own coordinates (a legend placed under the
                # panel by the paper style is anchored with an offset in points: carried
                # over as it is, it would land far outside the figure)
                bb = leg.get_bbox_to_anchor()
                inv = ax.transAxes.inverted()
                (x0, y0), (x1, y1) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
                kw["bbox_to_anchor"] = (x0, y0, x1 - x0, y1 - y0)
                kw["bbox_transform"] = ax.transAxes
    if loc is not None:
        kw["loc"] = loc
    ax.legend(handles, labels, **kw)


def apply_recipe(fig, recipe) -> dict:
    """Apply a recipe's edits to a figure (already in its base style); returns what was
    done ({"hidden": [...], "renamed": [...]}). Only the look changes: the data of every
    series stays as it is. Raises ``RecipeError`` for an edit that does not fit this figure
    (a panel or series it does not have, a log axis over data that is not positive)."""
    import numpy as np
    r = validate_recipe(recipe)
    panels = _panels(fig)
    n = len(panels)
    done: dict = dict(hidden=[], renamed=[])

    def panel(i, what):
        if not 0 <= int(i) < n:
            raise RecipeError(f"{what}: this figure has panels 0-{n - 1}, not {i}")
        return panels[int(i)]
    for i, name in r.hidden_series:
        ax = panel(i, f"hidden series {name!r}")
        arts = dict(_series(ax)).get(name)
        if arts is None:
            raise RecipeError(f"panel {i} has no series {name!r} (it has "
                              f"{', '.join(repr(s) for s, _ in _series(ax)) or 'none'})")
        for a in arts:
            a.set_visible(False)
            if hasattr(a, "set_label"):
                a.set_label("_hidden_" + name)
        for c in ax.containers:                 # error bars and bar sets: their legend entry
            if c.get_label() == name:
                c.set_label("_hidden_" + name)
        done["hidden"].append([int(i), name])
    for i, old, new in r.rename:
        ax = panel(i, f"rename {old!r}")
        arts = dict(_series(ax)).get(old)
        if arts is None:
            raise RecipeError(f"panel {i} has no series {old!r} to rename")
        for a in arts[:1]:
            a.set_label(new)
        for c in ax.containers:
            if c.get_label() == old:
                c.set_label(new)
        done["renamed"].append([int(i), old, new])
    if r.palette:
        cols = _palette_colours(r.palette)
        for ax in panels:
            k = 0
            for name, arts in _series(ax):
                if name.endswith("(map)") or not any(a.get_visible() for a in arts):
                    continue
                cont = [c for c in ax.containers if c.get_label() == name]
                own = (cont[0] if cont else arts[0]).get_label() if arts else ""
                if not own or own.startswith("_"):
                    continue                  # an unnamed guide (a marker line): as drawn
                c = cols[k % len(cols)]
                for a in arts:
                    if hasattr(a, "get_array") and a.get_array() is not None:
                        continue                      # coloured by value: the colour map's
                    if hasattr(a, "set_color"):
                        a.set_color(c)
                    elif hasattr(a, "set_facecolor"):
                        a.set_facecolor(c)
                k += 1
    if r.cmap or r.cmap_reverse:
        import matplotlib
        for ax in panels:
            for m in _mappables(ax):
                base = r.cmap or m.get_cmap().name
                if r.cmap_reverse:
                    base = base[:-2] if base.endswith("_r") else base + "_r"
                m.set_cmap(matplotlib.colormaps[base])
    for k, pe in r.panels.items():
        ax = panel(k, "panel edit")
        for axis in "xy":
            sc = pe.get(f"{axis}scale")
            if sc == "log":
                xy = [ln.get_xydata() for ln in ax.get_lines() if ln.get_visible()]
                col = 0 if axis == "x" else 1
                vals = np.concatenate([np.asarray(a, float)[:, col] for a in xy if len(a)]) \
                    if xy else np.array([])
                vals = vals[np.isfinite(vals)]
                lim = pe.get(f"{axis}lim")
                if (lim is None and len(vals) and np.all(vals <= 0)):
                    raise RecipeError(f"panel {k}: a log {axis} axis needs positive values; "
                                      f"this panel's are all at or below zero")
            if sc:
                getattr(ax, f"set_{axis}scale")(sc)
            if pe.get(f"{axis}lim") is not None:
                getattr(ax, f"set_{axis}lim")(*pe[f"{axis}lim"])
        if pe.get("clim") is not None:
            ms = _mappables(ax)
            if not ms:
                raise RecipeError(f"panel {k} has no map or coloured points for colour limits")
            for m in ms:
                m.set_clim(*pe["clim"])
        for what in ("title", "xlabel", "ylabel"):
            if pe.get(what) is not None:
                getattr(ax, f"set_{what}")(pe[what])
    changed = bool(done["hidden"] or done["renamed"] or r.palette)
    for idx, ax in enumerate(panels):       # legends: shown series, new names, new places
        loc = r.panels.get(str(idx), {}).get("legend_loc")
        if loc is not None:
            _rebuild_legend(ax, loc)
        elif changed and ax.get_legend() is not None:
            _rebuild_legend(ax, None)
    for i in r.hidden_panels:
        ax = panel(i, "hidden panel")
        ax.set_visible(False)
        for c in list(fig.axes):            # its colour bar goes with it
            cb = getattr(c, "_colorbar", None)
            if cb is not None and getattr(cb.mappable, "axes", None) is ax:
                c.set_visible(False)
    if r.letters is not None:
        lettered = [t for ax in fig.axes for t in ax.texts if t.get_gid() == "tarang-letter"]
        if r.letters is False:
            for t in lettered:
                t.set_visible(False)
        elif not lettered:
            shown = [ax for ax in panels if ax.get_visible()]
            for i, ax in enumerate(shown):
                if len(shown) > 1:
                    ax.annotate(_letter(i), xy=(0, 1), xycoords="axes fraction",
                                xytext=(-2, 4), textcoords="offset points", ha="right",
                                va="bottom", fontweight="bold", gid="tarang-letter",
                                annotation_clip=False)
    if float(r.font_scale) != 1.0:
        from matplotlib.text import Text
        for ax in fig.axes:
            fs = ax.xaxis.get_ticklabels()[0].get_fontsize() if ax.xaxis.get_ticklabels() else 8
            ax.tick_params(labelsize=fs * float(r.font_scale))
        for txt in fig.findobj(Text):
            txt.set_fontsize(txt.get_fontsize() * float(r.font_scale))
    if r.size_in is not None:
        fig.set_size_inches(*r.size_in)
    if r.hidden_panels or r.size_in is not None or float(r.font_scale) != 1.0 or done["hidden"]:
        _layout(fig)
    return done


def edited_path(path) -> Path:
    """Where the edited version of a figure goes: ``figures_edited/`` instead of
    ``figures/`` (a figure outside a figures folder: an ``edited/`` folder beside it)."""
    parts = list(Path(path).parts)
    for i in range(len(parts) - 1, -1, -1):
        if parts[i] == "figures":
            parts[i] = EDIT_FOLDER
            return Path(*parts)
    return Path(path).parent / "edited" / Path(path).name


def source_of(path) -> Path:
    """The kept figure (``<name>_fig.pickle``) of a screen figure, or the path itself when it
    is already a kept figure."""
    p = Path(path)
    if p.name.endswith(SOURCE_SUFFIX):
        return p
    return p.with_name(p.stem + SOURCE_SUFFIX)


def load_kept(src) -> "object":
    """A kept figure, ready to draw. A figure kept by a different matplotlib version may not
    load: the error says which versions, and that running its stage again (locally, free
    for local stages) keeps it anew. Loading a pickle runs code: only for design folders you
    made yourself."""
    import pickle
    src = Path(src)
    try:
        fig = pickle.loads(src.read_bytes())
    except Exception as err:                                  # noqa: BLE001
        made = "?"
        meta = src.with_name(src.name[:-len(SOURCE_SUFFIX)] + "_meta.json")
        try:
            made = json.loads(meta.read_text(encoding="utf-8"))["versions"]["matplotlib"]
        except Exception:                                     # noqa: BLE001
            pass
        import matplotlib
        raise RecipeError(f"{src.name} could not be read ({type(err).__name__}): kept with "
                          f"matplotlib {made}, this is {matplotlib.__version__}. Run its stage "
                          "again to keep the figure anew.") from err
    if fig.canvas is None or not hasattr(fig.canvas, "get_renderer"):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)
    return fig


def _styled_kept(src, recipe: "Recipe"):
    """The kept figure in the recipe's base style, as ``restyle`` would draw it."""
    old = dict(SETTINGS)
    try:
        if recipe.base_style != "screen":
            SETTINGS["styles"] = [recipe.base_style]
            SETTINGS["style"] = recipe.base_style
        fig = load_kept(src)
        if recipe.base_style == "screen":
            if getattr(fig, "_tarang_layout", True) is not False:
                _layout(fig)
        else:
            to_style(fig, recipe.base_style)
        return fig
    finally:
        SETTINGS.clear()
        SETTINGS.update(old)


def _tight_kw(fig) -> dict:
    """bbox_inches="tight" unless something lies far outside the figure (then the tight box
    would be huge, and so would the image): the figure's own size."""
    try:
        r = fig.canvas.get_renderer()
        bb = fig.get_tightbbox(r)
        w, h = fig.get_size_inches()
        if bb is not None and (bb.width > 3 * w or bb.height > 3 * h):
            return dict(bbox_inches=None)
    except Exception:                                         # noqa: BLE001
        pass
    return dict(bbox_inches="tight", pad_inches=0.03)


def render(src, recipe=None, dpi: int = 110) -> bytes:
    """The edited figure as PNG bytes (the editor's live preview); nothing is written."""
    import io
    import matplotlib.pyplot as plt
    r = validate_recipe(recipe)
    fig = _styled_kept(src, r)
    try:
        apply_recipe(fig, r)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi, **_tight_kw(fig))
        return buf.getvalue()
    finally:
        plt.close(fig)


def edit(src, recipe=None, out=None, notes: Optional[list] = None) -> list[Path]:
    """Redraw a kept figure with a recipe and save it: ``figures_edited/<name>.<format>`` for
    each of the recipe's formats and ``<name>_edit.json`` (the recipe, with the kept figure
    it came from, what it hid and the versions). The kept figure is never changed. ``src``:
    the kept figure or its screen png; ``out``: the png path to write (default
    ``edited_path``). Returns the files written."""
    import matplotlib.pyplot as plt
    src = source_of(src)
    if not src.exists():
        raise RecipeError(f"no kept figure {src.name}: figures are kept from TARANG v0.2.0 "
                          "on (run its stage again)")
    r = validate_recipe(recipe)
    screen = src.with_name(src.name[:-len(SOURCE_SUFFIX)] + ".png")
    target = Path(out) if out else edited_path(screen)
    target.parent.mkdir(parents=True, exist_ok=True)
    fig = _styled_kept(src, r)
    written = []
    try:
        done = apply_recipe(fig, r)
        for fmt in r.formats:
            kw = {"dpi": int(r.dpi or SETTINGS["dpi"])} if fmt == "png" else {}
            written.append(_write(fig, target.with_suffix("." + fmt), notes,
                                  **_tight_kw(fig), **kw))
    finally:
        plt.close(fig)
    rec = dict(r)
    try:
        rel = os.path.relpath(src, target.parent)
    except ValueError:
        rel = str(src)
    rec.update(source=Path(rel).as_posix(), hidden=done["hidden"],
               made=dt.datetime.now().isoformat(timespec="seconds"), versions=versions(),
               note="Edits change how the figure looks, never its numbers: the numbers are "
                    "the kept figure's (its _data.csv beside the screen figure). 'hidden' "
                    "lists the series left out of this version.")
    js = target.with_name(target.stem + RECIPE_SUFFIX)
    js.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    written.append(js)
    return written


def load_recipe(path) -> "Recipe":
    """A saved recipe (``<name>_edit.json``), checked."""
    rec = json.loads(Path(path).read_text(encoding="utf-8"))
    return validate_recipe(rec)


def recipes(root) -> list[Path]:
    """Every saved recipe under ``root``."""
    return sorted(Path(root).rglob("*" + RECIPE_SUFFIX))


def edited_version(path) -> Optional[Path]:
    """The edited version of a screen figure, if one was saved (with its recipe)."""
    e = edited_path(path).with_suffix(".png")
    return e if e.exists() and e.with_name(e.stem + RECIPE_SUFFIX).exists() else None


def reapply(root, notes: Optional[list] = None) -> list[Path]:
    """Every saved edit under ``root`` drawn again from its kept figure (after its stage ran
    again with new numbers): the same edits on the new figure. A recipe that no longer fits
    (a series that is gone) is reported in ``notes`` and left as it was."""
    out = []
    for js in recipes(root):
        try:
            rec = json.loads(js.read_text(encoding="utf-8"))
            src = (js.parent / rec.get("source", "")).resolve()
            out += edit(src, rec, out=js.with_name(js.name[:-len(RECIPE_SUFFIX)] + ".png"),
                        notes=notes)
        except Exception as err:                              # noqa: BLE001
            if notes is not None:
                notes.append(f"{js.name}: not applied ({err})")
    return out


def main(argv=None) -> int:
    """python -m tarang.figures restyle <folder> --style paper [slides ...] [--widths ONE TWO]
    [--formats png pdf] [--dpi N]: redraw every figure kept under a design folder (or any
    folder) in other styles, from the same data, without a simulation.
    python -m tarang.figures edit <kept figure> --recipe <name>_edit.json [--style paper]:
    redraw one figure with a recipe of edits (figures_edited/).
    python -m tarang.figures reapply <folder>: every saved edit again, after a stage ran
    again."""
    import argparse
    ap = argparse.ArgumentParser(prog="python -m tarang.figures", description=main.__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("restyle", help="redraw kept figures in another style")
    r.add_argument("folder", type=Path)
    r.add_argument("--style", required=True, nargs="+", choices=STYLES,
                   help="one or more styles, each into its own folder")
    r.add_argument("--widths", nargs=2, type=float, metavar=("ONE", "TWO"),
                   help="custom style: one-column and wide figure widths, inches")
    r.add_argument("--formats", nargs="+", choices=FORMATS)
    r.add_argument("--dpi", type=int)
    e = sub.add_parser("edit", help="redraw one kept figure with a recipe of edits")
    e.add_argument("figure", type=Path, help="the kept figure (<name>_fig.pickle) or its png")
    e.add_argument("--recipe", type=Path, required=True, help="<name>_edit.json")
    e.add_argument("--style", choices=STYLES, help="the base style (overrides the recipe's)")
    e.add_argument("--out", type=Path, help="png to write (default: figures_edited/<name>.png)")
    ra = sub.add_parser("reapply", help="apply every saved edit under a folder again")
    ra.add_argument("folder", type=Path)
    a = ap.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    if a.cmd == "edit":
        rec = json.loads(a.recipe.read_text(encoding="utf-8"))
        if a.style:
            rec["base_style"] = a.style
        try:
            files = edit(a.figure, rec, out=a.out)
        except RecipeError as err:
            print(f"Not edited: {err}")
            return 1
        print("Edited: " + ", ".join(str(f) for f in files))
        return 0
    if a.cmd == "reapply":
        notes: list = []
        files = reapply(a.folder, notes=notes)
        for m in notes:
            print("  " + m)
        n = len(recipes(a.folder))
        print(f"{n - len(notes)} of {n} edited figures drawn again from their kept figures")
        return 0 if not notes else 1
    folder = a.folder
    formats, dpi, widths = a.formats, a.dpi, a.widths
    toml = folder / "design.toml"
    if toml.exists():                         # a design folder: its own figure settings
        from tarang.design.config import DesignConfig
        cfg = DesignConfig.load(toml)
        formats = formats or cfg.run.figure_formats
        dpi = dpi or cfg.run.figure_dpi
        widths = widths or cfg.run.figure_widths_in
    n = len(sources(folder))
    if not n:
        print(f"No kept figures under {folder}: figures are kept from TARANG v0.2.0 on "
              "(run the stages again, locally, to keep theirs).")
        return 1
    notes: list = []
    styles = list(dict.fromkeys(a.style))
    out = restyle(folder, styles if len(styles) > 1 else styles[0], formats=formats, dpi=dpi,
                  widths=widths, notes=notes)
    for m in notes:
        print("  " + m)
    where = sorted({str(p.parent) for p in out})
    print(f"{len(out)} of {n * len(styles)} figures redrawn in the {', '.join(styles)} "
          f"style{'s' if len(styles) > 1 else ''} -> "
          + (where[0] + (f" (and {len(where) - 1} more folders)" if len(where) > 1 else "")
             if where else "nothing written"))
    return 0 if out else 1


if __name__ == "__main__":
    raise SystemExit(main())
