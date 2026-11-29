"""v0.2.0, phase E: grating variants of apodised gratings written as drawn; journal-sized,
greyscale-readable paper figures; the mode-family map."""
from __future__ import annotations


import pytest

TEETH = [[0.0, 0.40], [0.56, 0.38], [1.10, 0.33], [1.62, 0.30], [2.13, 0.28]]


def _p(**kw):
    p = dict(name="t", goal="comb_ring", wavelength_um=0.78, waveguide_width_um=0.5,
             ring_radius_um=None, bus_length_um=100.0, couplers=[["ap", "apodised"]],
             reference_waveguide=True, grating_period_um=0.56, grating_fill_factor=0.7,
             grating_teeth=5, uniform_teeth=5, grating_etch="full", grating_width_um=10.0,
             taper_length_um=50.0, grating_tooth_bias_um=[0.02], grating_period_offsets_um=[0.01],
             grating_teeth_list=TEETH, tone="structure", trench_width_um=3.0,
             layers={"waveguide": [1, 0], "ring": [1, 0], "taper": [1, 0], "grating": [1, 0],
                     "chip": [99, 0], "lane": [98, 0]})
    p.update(kw)
    return p


def test_apodised_variants_list_every_tooth_as_drawn(tmp_path):
    gdstk = pytest.importorskip("gdstk")
    from tarang.design import layout
    p = _p()
    gv = layout.grating_variant_list(p)
    rows, per_tooth = layout.variant_rows(p, gv)
    assert {r["kind"] for r in rows} == {"apodised"}                  # no uniform on this mask
    assert all(r["tooth_um"] is None and r["period_um"] is None for r in rows)
    assert {r["tag"]: r["position_scale"] for r in rows} == {"toothp20nm": 1.0,
                                                             "periodp10nm": pytest.approx(0.57 / 0.56)}
    files = {f.name: f for f in layout.build_gds(p, tmp_path)}
    cells = {c.name: c for c in gdstk.read_gds(str(files["grating_variants_ap.gds"])).cells}
    for tag in ("toothp20nm", "periodp10nm"):
        drawn = sorted((round(b[0][0], 4), round(b[1][0] - b[0][0], 4))
                       for b in (q.bounding_box() for q in cells[f"waveguide_ap_{tag}"].polygons)
                       if abs(b[1][1] - b[0][1] - 10.0) < 1e-6 and b[0][0] > 99.99)
        g0 = drawn[0][0] - next(t["start_um"] for t in per_tooth if t["tag"] == tag and t["tooth"] == 1)
        listed = [(round(g0 + t["start_um"], 4), t["length_um"]) for t in per_tooth if t["tag"] == tag]
        assert [d[1] for d in drawn] == pytest.approx([x[1] for x in listed], abs=6e-4)                    # GDS grid: 1 nm
        assert [d[0] for d in drawn] == pytest.approx([x[0] for x in listed], abs=6e-4)                    # GDS grid: 1 nm
    # both kinds on one mask: uniform rows keep their tooth and trench
    rows, _ = layout.variant_rows(_p(couplers=[["gc", "uniform"], ["ap", "apodised"]]), gv)
    assert [r["kind"] for r in rows].count("uniform") == 2 and rows[0]["tooth_um"] is not None


def test_apodised_variant_that_closes_a_trench_is_refused():
    from tarang.design import layout
    with pytest.raises(ValueError, match="trench after tooth"):
        layout.variant_teeth(TEETH, 0.56, bias=0.25)
    assert len(layout.variant_teeth(TEETH, 0.56, bias=0.02)) == 5


# ---- paper figures: IEEE sizes, readable in greyscale ------------------------------------ #
def test_paper_figures_are_ieee_sized_and_dash_lines_that_print_as_one_grey(tmp_path,
                                                                           monkeypatch):
    from tarang import figures as figs
    from tarang.design import visuals
    monkeypatch.setitem(figs.SETTINGS, "style", "paper")
    plt = visuals._plt()
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, c in enumerate(visuals.PALETTE[:4]):          # Okabe-Ito blue, vermilion, green, purple
        ax.plot([0, 1], [k, k + 1], color=c, label=f"s{k}")
    ax.legend()
    assert figs.grey_clashes(ax)                         # 0.15-0.29 luminance: one grey
    figs.save(fig, tmp_path / "figures" / "g.png", close=False)
    assert fig.get_size_inches()[0] == pytest.approx(3.5)
    assert len({str(ln.get_linestyle()) for ln in ax.get_lines()}) == 4
    assert figs.grey_clashes(ax) == []
    plt.close(fig)
    # colours already distinct in grey keep their solid lines
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot([0, 1], [0, 1], color="#000000", label="black")
    ax.plot([0, 1], [1, 2], color="#F0E442", label="yellow")
    ax.legend()
    figs.save(fig, tmp_path / "figures" / "h.png", close=False)
    assert {str(ln.get_linestyle()) for ln in ax.get_lines()} == {"-"}
    plt.close(fig)
    # the screen style is drawn as it is
    monkeypatch.setitem(figs.SETTINGS, "style", "screen")
    fig, ax = plt.subplots()
    for k, c in enumerate(visuals.PALETTE[:3]):
        ax.plot([0, 1], [k, k + 1], color=c, label=f"s{k}")
    figs.save(fig, tmp_path / "figures" / "s.png", close=False)
    assert {str(ln.get_linestyle()) for ln in ax.get_lines()} == {"-"}
    plt.close(fig)


def test_luminance_is_the_printed_grey():
    from tarang.figures import luminance
    assert luminance("#000000") == pytest.approx(0.0)
    assert luminance("#ffffff") == pytest.approx(1.0)
    assert luminance("#808080") == pytest.approx(0.2159, abs=1e-3)


# ---- mode-family map ------------------------------------------------------------------------ #
def test_mode_family_map_from_v020_records():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from tarang.waveguide.dispersion_mapping.maps import mode_family_map
    rows = [dict(H=0.4, W=0.50, guided_families=["TE00", "TM00", "TM10"], guided_one_side=["TM10"]),
            dict(H=0.4, W=0.55, guided_families=["TE00", "TM00", "TM10"], guided_one_side=[]),
            dict(H=0.4, W=0.60, guided_families=["TE00", "TM00", "TM10", "TE10"], guided_one_side=[])]
    fig = mode_family_map(rows, plt)
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert "TE00 TM00\nTM10 TE10" in texts and texts.count("TE00 TM00\nTM10") == 2
    assert any(ln.get_marker() == "*" for ln in fig.axes[0].get_lines())    # one side only
    plt.close(fig)
    assert mode_family_map([dict(H=0.4, W=0.5)], plt) is None              # older records


def test_paper_convergence_figure_fits_two_columns(tmp_path):
    """The three-panel mesh-convergence figure: its axis labels and end-point labels used to
    run past the panels, making the saved figure 7.3 in wide (wider than an IEEE page)."""
    import json
    import os
    import subprocess
    import sys
    from pathlib import Path
    from PIL import Image
    from tarang.figures import TWO_COLUMN_IN
    root = Path(__file__).resolve().parents[1]
    data = tmp_path / "conv.jsonl"
    with open(data, "w", encoding="utf-8") as f:
        for s, D, n, g in ((50, 372.37, 1.70906, 2.2228), (60, 372.82, 1.70910, 2.2227),
                           (70, 372.92, 1.70906, 2.2227), (80, 373.11, 1.70908, 2.2227),
                           (90, 373.23, 1.70909, 2.2227)):
            f.write(json.dumps(dict(H=0.7, W=1.0, wl0=1.55, steps=s, snap=True, bend_radius=None,
                                    D_TE0=D, neff_TE=[n], ng_TE0=g, guided_TE=1)) + "\n")
    env = dict(os.environ, PYTHONPATH=str(root), MPLBACKEND="Agg", TARANG_FIGURE_FORMATS="png",
               TARANG_FIGURE_DPI="100", TARANG_FIGURE_STYLE="paper")
    r = subprocess.run([sys.executable, "-m", "tarang.waveguide.dispersion_mapping.convergence",
                        "--data", str(data), "--plot-only", "--plots-dir", str(tmp_path / "p")],
                       cwd=tmp_path, env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout + r.stderr
    w = Image.open(tmp_path / "p" / "conv_H700_W1000.png").size[0] / 100
    assert w <= TWO_COLUMN_IN + 0.02


# ------------------------------------------- greyscale regions and the mesh-check series
def _map_records():
    """A 3 x 6 (H, W) map: normal at the narrow end, target in the middle, multimode wide."""
    rows = []
    for H in (0.68, 0.70, 0.72):
        for k, W in enumerate((0.6, 0.7, 0.8, 0.9, 1.0, 1.2)):
            D = (-300.0, -120.0, 60.0, 220.0, 300.0, 260.0)[k] + (H - 0.7) * 200
            multi = W >= 1.0
            ne = 1.55 + 0.2 * W
            rows.append(dict(H=H, W=W, wl0=1.55, steps=50, core="si3n4", substrate="sio2",
                             cladding=None, box=4.0, n_cut=1.444, margin=0.005, D_TE0=D,
                             D_TM0=D - 150.0,
                             ng_TE0=2.22, ng_TM0=2.20, Aeff_TE0_um2=0.9, Gamma_TE0=0.6,
                             neff_TE=[ne, 1.46 if multi else 1.43], neff_TM=[ne - 0.03, 1.40],
                             hybrid_TE=[False, False], hybrid_TM=[False, False],
                             beta2_TE0=-D * 1.3, beta2_TM0=-(D - 150.0) * 1.3, n_shift=0.0,
                             loss_TE0_dB_cm=0.0, guided_TE_margin=2 if multi else 1,
                             guided_TM_margin=1, guided_counts_valid=True, te0_gap_to_next=0.05,
                             si_handle=False, pml=0, fit_resid_TE0=1e-6, fit_resid_TM0=1e-6,
                             guided_TE=2 if multi else 1, guided_TM=1, bend_radius=None))
    return rows


def test_map_regions_stay_apart_in_a_greyscale_print(tmp_path):
    """The regimes of the design map (normal, target, multimode) printed as three nearly
    equal light greys, and the red-blue D scale is dark at both ends in grey: normal
    dispersion now carries a hatch in every map, and no two filled legend keys print as the
    same grey with the same hatch."""
    import json
    import os
    import pickle
    import subprocess
    import sys
    from pathlib import Path
    from matplotlib.patches import Rectangle
    from tarang import figures as figs
    root = Path(__file__).resolve().parents[1]
    data = tmp_path / "map_50steps.jsonl"
    data.write_text("\n".join(json.dumps(r) for r in _map_records()) + "\n", encoding="utf-8")
    env = dict(os.environ, PYTHONPATH=str(root), MPLBACKEND="Agg", TARANG_FIGURE_FORMATS="png",
               TARANG_FIGURE_DPI="60", TARANG_FIGURE_STYLE="paper")
    r = subprocess.run([sys.executable, "-m", "tarang.waveguide.dispersion_mapping.maps",
                        "--data", str(data), "--plots-dir", str(tmp_path / "p"), "--overwrite"],
                       cwd=tmp_path, env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout + r.stderr

    def fig(rel):
        return pickle.loads((tmp_path / "p" / rel).read_bytes())

    def hatched(ax):
        return [p for p in ax.patches if isinstance(p, Rectangle) and p.get_hatch()]

    dm = fig("design_map_fig.pickle")
    a, b = [ax for ax in dm.axes if ax.get_label() != "<colorbar>"][:2]
    assert hatched(a) and all(p.get_hatch() == "//" for p in hatched(a))   # D < 0 cells
    assert {p.get_hatch() for p in hatched(b)} == {"//", "\\\\"}          # normal, multimode
    assert figs.patch_grey_clashes(b) == []
    keys = {t.get_text(): getattr(h, "get_hatch", lambda: None)()
            for h, t in zip(b.get_legend().legend_handles, b.get_legend().get_texts())}
    assert keys["Normal dispersion (D < 0)"] == "//" and not keys[
        "TARGET: anomalous + single TE mode"]
    for rel in ("maps/map6_robust_window_fig.pickle", "maps/map10_TE_TM_anomalous_fig.pickle",
                "maps/map1_dispersion_D_fig.pickle"):
        ax = fig(rel).axes[0]
        assert figs.patch_grey_clashes(ax) == [], rel
    assert hatched(fig("maps/map1_dispersion_D_fig.pickle").axes[0])
    # every figure is kept, so it can be restyled (maps 1-3 were not: a contour label made
    # by a lambda cannot be pickled)
    pngs = [q for q in (tmp_path / "p").rglob("*.png")]
    assert pngs and all(q.with_name(q.stem + figs.SOURCE_SUFFIX).exists() for q in pngs), [
        q.name for q in pngs if not q.with_name(q.stem + figs.SOURCE_SUFFIX).exists()]


def test_patch_grey_clashes_finds_regions_that_print_alike():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from tarang import figures as figs
    fig, ax = plt.subplots()
    ax.legend(handles=[Patch(facecolor="#d9d9d9", label="a"), Patch(facecolor="#b8e6b0", label="b")])
    assert figs.patch_grey_clashes(ax) == [("a", "b")]
    ax.legend(handles=[Patch(facecolor="#d9d9d9", hatch="//", label="a"),
                       Patch(facecolor="#b8e6b0", label="b")])
    assert figs.patch_grey_clashes(ax) == []
    plt.close(fig)


def test_one_and_two_sided_snapping_are_two_series_and_two_files(tmp_path):
    """A geometry checked with the grid snapped one-sided and two-sided: both were labelled
    "(straight)" in the summary and both wrote conv_H700_W1000.png, the second over the
    first. Each now has its own file and its own legend entry, and the tables say which."""
    import csv
    import json
    import os
    import pickle
    import subprocess
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    data = tmp_path / "conv.jsonl"
    with open(data, "w", encoding="utf-8") as f:
        for s, D in ((50, 373.99), (60, 374.03), (70, 376.81)):
            base = dict(H=0.7, W=1.0, wl0=1.55, steps=s, bend_radius=None, D_TE0=D,
                        neff_TE=[1.71], ng_TE0=2.22, guided_TE=1)
            f.write(json.dumps(dict(base, snap=False, D_TE0=D + 5)) + "\n")
            f.write(json.dumps(dict(base, snap=True)) + "\n")               # one-sided (old)
            f.write(json.dumps(dict(base, snap=True, snap_sides=2, D_TE0=D - 1)) + "\n")
    env = dict(os.environ, PYTHONPATH=str(root), MPLBACKEND="Agg", TARANG_FIGURE_FORMATS="png",
               TARANG_FIGURE_DPI="50")
    r = subprocess.run([sys.executable, "-m", "tarang.waveguide.dispersion_mapping.convergence",
                        "--data", str(data), "--plot-only", "--plots-dir", str(tmp_path / "p")],
                       cwd=tmp_path, env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout + r.stderr
    p = tmp_path / "p"
    for name in ("conv_H700_W1000", "conv_H700_W1000_snap1side", "conv_H700_W1000_unsnapped"):
        assert (p / f"{name}.png").exists(), name
    labels = [t.get_text() for t in
              pickle.loads((p / "conv_summary_fig.pickle").read_bytes()).axes[0].get_legend().get_texts()]
    assert labels[:3] == ["not snapped", "snapped onto the faces", "snapped, inside/outside mean"]
    rows = list(csv.DictReader(open(p / "mesh_band.csv", encoding="utf-8")))
    assert sorted(row["snap_sides"] for row in rows) == ["", "1", "2"]


def test_a_geometry_snapped_only_one_sided_keeps_its_file_name():
    from tarang.waveguide.dispersion_mapping.convergence import snap_suffix
    assert snap_suffix(True, 1, two_sided_too=False) == ""          # older designs: unchanged
    assert snap_suffix(True, 1, two_sided_too=True) == "_snap1side"
    assert snap_suffix(True, 2, two_sided_too=True) == ""
    assert snap_suffix(False, 1, two_sided_too=True) == "_unsnapped"


def test_mesh_check_ticks_are_the_steps_evenly_spaced(tmp_path):
    """Against the cell size (1/steps) the fine end's ticks ran together ('9.78.6' over
    '8090' in the paper style); the panels now run over the steps per wavelength."""
    import json
    import os
    import pickle
    import subprocess
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    data = tmp_path / "conv.jsonl"
    data.write_text("\n".join(json.dumps(dict(H=0.7, W=1.0, wl0=1.55, steps=s, bend_radius=None,
                                              D_TE0=370.0 + s / 50, neff_TE=[1.71],
                                              ng_TE0=2.22, guided_TE=1, snap=True, snap_sides=2))
                              for s in (50, 60, 70, 80, 90)) + "\n", encoding="utf-8")
    env = dict(os.environ, PYTHONPATH=str(root), MPLBACKEND="Agg", TARANG_FIGURE_FORMATS="png",
               TARANG_FIGURE_DPI="50", TARANG_FIGURE_STYLE="paper")
    r = subprocess.run([sys.executable, "-m", "tarang.waveguide.dispersion_mapping.convergence",
                        "--data", str(data), "--plot-only", "--plots-dir", str(tmp_path / "p")],
                       cwd=tmp_path, env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stdout + r.stderr
    fig = pickle.loads((tmp_path / "p" / "conv_H700_W1000_fig.pickle").read_bytes())
    ax = fig.axes[0]
    assert list(ax.get_xticks()) == [50, 60, 70, 80, 90]
    assert [t.get_text().split("\n")[0] for t in ax.get_xticklabels()] == ["50", "60", "70", "80",
                                                                           "90"]


def test_a_long_axis_label_is_made_to_fit_its_panel():
    """A colour bar's label in the slide text ran past the top of its panel into the title;
    it is made smaller, but not below the style's tick size."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from tarang import figures as figs
    fig, ax = plt.subplots(figsize=(8, 3))
    im = ax.pcolormesh(np.arange(12).reshape(3, 4))
    cb = fig.colorbar(im, ax=ax, label="a rather long colour bar label [ps/(nm·km)], clipped "
                                       "at both ends of its scale")
    figs.to_style(fig, "slides")
    r = fig.canvas.get_renderer()
    lab = cb.ax.yaxis.label
    assert lab.get_fontsize() >= figs.SLIDE_FONTS["tick"][0]
    assert (lab.get_window_extent(r).height <= cb.ax.get_window_extent(r).height * 1.03
            or lab.get_fontsize() == figs.SLIDE_FONTS["tick"][0])
    plt.close(fig)
