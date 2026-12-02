"""v0.3.0 delivery 3: several figure styles at once, and the plot editor."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def figs(monkeypatch):
    """Figures kept with their numbers, screen only, small png."""
    import matplotlib
    matplotlib.use("Agg")
    from tarang import figures
    for k, v in dict(formats=["png"], dpi=60, style="screen", styles=[], data=True).items():
        monkeypatch.setitem(figures.SETTINGS, k, v)
    return figures


def _figure(seed=0, wide=True):
    """Two panels: two labelled lines with a legend, and a map with a colour bar."""
    import matplotlib.pyplot as plt
    import numpy as np
    rng = np.random.default_rng(seed)
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.5) if wide else (6, 3.5))
    x = np.linspace(1.0, 2.0, 40)
    a.plot(x, x ** 2 + seed, label="TE00")
    a.plot(x, x ** 1.5 + seed, label="TM00")
    a.legend()
    a.set_xlabel("Wavelength (µm)")
    a.set_ylabel("n_g")
    a.set_title("group index")
    m = b.pcolormesh(rng.random((5, 6)))
    fig.colorbar(m, ax=b)
    return fig


def _run(tmp_path, figs, seed=0):
    from tarang.design.config import DesignConfig
    run = tmp_path / "d"
    (run / "figures").mkdir(parents=True, exist_ok=True)
    if not (run / "design.toml").exists():
        DesignConfig().save(run / "design.toml")
    figs.save(_figure(seed), run / "figures" / "2c_test.png")
    return run


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---- settings ------------------------------------------------------------------------------ #
def _old_file(tmp_path, style):
    from tarang.design.config import DesignConfig
    DesignConfig().save(tmp_path / "new.toml")
    txt = (tmp_path / "new.toml").read_text(encoding="utf-8")
    txt = "\n".join(ln for ln in txt.splitlines() if not ln.startswith("figure_styles"))
    txt = txt.replace('figure_style = "screen"', f'figure_style = "{style}"')
    p = tmp_path / f"old_{style}.toml"
    p.write_text(txt, encoding="utf-8")
    return p


@pytest.mark.parametrize("style, want", [("screen", ["screen"]), ("paper", ["screen", "paper"]),
                                         ("slides", ["screen", "slides"])])
def test_an_old_single_style_loads_as_a_list_and_survives_saving(tmp_path, style, want):
    from tarang.design.config import DesignConfig, figure_styles
    cfg = DesignConfig.load(_old_file(tmp_path, style))
    assert figure_styles(cfg) == want
    cfg.save(tmp_path / "again.toml")
    assert figure_styles(DesignConfig.load(tmp_path / "again.toml")) == want


def test_a_new_design_draws_screen_and_paper(tmp_path):
    from tarang.design import templates_dir
    from tarang.design.config import DesignConfig, figure_styles
    from tarang.gui import data
    assert figure_styles(DesignConfig()) == ["screen", "paper"]
    for ex in sorted(templates_dir().glob("design_*.toml")):       # the worked examples too
        assert figure_styles(DesignConfig.load(ex)) == ["screen", "paper"], ex.name
        d = data.new_design(tmp_path / ex.stem, ex.stem, 1.55, ex)
        assert figure_styles(DesignConfig.load(d)) == ["screen", "paper"]


def test_a_file_with_no_figure_line_draws_the_screen_figures_only(tmp_path):
    """Design files older than figure_style (v0.2.0) drew the screen figures only."""
    from tarang.design.config import DesignConfig, figure_styles
    p = _old_file(tmp_path, "screen")
    txt = "\n".join(ln for ln in p.read_text(encoding="utf-8").splitlines()
                    if not ln.startswith("figure_style"))
    p.write_text(txt, encoding="utf-8")
    cfg = DesignConfig.load(p)
    assert figure_styles(cfg) == ["screen"]
    cfg.save(tmp_path / "again.toml")
    assert figure_styles(DesignConfig.load(tmp_path / "again.toml")) == ["screen"]


def test_the_examples_and_their_packaged_copies_match():
    for ex in sorted((ROOT / "examples").glob("design_*.toml")):
        assert ex.read_bytes() == (ROOT / "tarang" / "design" / "templates" / ex.name).read_bytes()


def test_figure_styles_are_in_no_stage_key(tmp_path):
    from tarang.design.config import DesignConfig
    from tarang.design.stages import STAGE_NAMES, settings_key
    a = DesignConfig.load(_old_file(tmp_path, "screen"))
    b = DesignConfig.load(_old_file(tmp_path, "screen"))
    b.run.figure_styles = ["screen", "paper", "custom", "slides"]
    for stage in STAGE_NAMES:
        assert settings_key(a, stage) == settings_key(b, stage), stage


def test_a_bad_style_in_the_list_is_named():
    from tarang.design.config import DesignConfig, implausible
    cfg = DesignConfig()
    cfg.run.figure_styles = ["screen", "poster"]
    assert "'poster'" in implausible(cfg)["run.figure_styles"]


def test_styles_are_normalised_and_reach_the_map_tools(figs, monkeypatch):
    assert figs.normalise_styles(["slides", "screen", "paper", "paper"]) == ["paper", "slides"]
    with pytest.raises(ValueError):
        figs.normalise_styles(["poster"])
    figs.configure(styles=["slides", "paper"])
    assert figs.SETTINGS["style"] == "paper" and figs.styles_now() == ["paper", "slides"]
    assert figs.env()["TARANG_FIGURE_STYLES"] == "paper,slides"
    monkeypatch.setenv("TARANG_FIGURE_STYLES", "slides,paper")
    assert figs._env_styles() == ["slides", "paper"]
    monkeypatch.delenv("TARANG_FIGURE_STYLES")
    monkeypatch.setenv("TARANG_FIGURE_STYLE", "custom")           # the older variable
    assert figs._env_styles() == ["custom"]


def test_code_that_sets_one_style_still_gets_that_style(figs, monkeypatch):
    monkeypatch.setitem(figs.SETTINGS, "styles", ["paper", "slides"])
    monkeypatch.setitem(figs.SETTINGS, "style", "screen")
    assert figs.styles_now() == []
    monkeypatch.setitem(figs.SETTINGS, "style", "slides")
    assert figs.styles_now() == ["slides"]


# ---- several styles at once ------------------------------------------------------------- #
def test_one_save_writes_every_ticked_style_with_the_same_numbers(tmp_path, figs):
    figs.configure(styles=["paper", "slides"])
    run = _run(tmp_path, figs)
    for folder in ("figures", "figures_paper", "figures_slides"):
        assert (run / folder / "2c_test.png").exists(), folder
    csvs = [(run / f / "2c_test_data.csv").read_text() for f in
            ("figures", "figures_paper", "figures_slides")]
    assert csvs[0] == csvs[1] == csvs[2]
    from PIL import Image
    w = {f: Image.open(run / f / "2c_test.png").size[0] for f in ("figures_paper", "figures_slides")}
    assert w["figures_slides"] > w["figures_paper"]           # 12 in against 7.16 in
    meta = json.loads((run / "figures_slides" / "2c_test_meta.json").read_text())
    assert meta["style"] == "slides"


def test_restyle_takes_several_styles(tmp_path, figs):
    run = _run(tmp_path, figs)
    out = figs.restyle(run, ["paper", "slides"], formats=["png"], dpi=50)
    assert {p.parent.name for p in out} == {"figures_paper", "figures_slides"}


@pytest.mark.real_figures              # the suite otherwise skips the stages' figure settings
def test_the_stages_draw_the_design_styles(tmp_path, monkeypatch):
    from tarang.design import visuals
    for k in ("formats", "dpi", "style", "styles", "data", "widths"):
        monkeypatch.setitem(visuals.SETTINGS, k, visuals.SETTINGS[k])     # restored after
    from tarang.design.config import DesignConfig
    from tarang.design.stages import Context
    from tarang.design.ui import Prompter
    import io
    cfg = DesignConfig()
    cfg.run.figure_styles = ["screen", "slides", "paper"]
    Context(cfg, Prompter(False, out=io.StringIO()), tmp_path / "r")
    assert visuals.SETTINGS["styles"] == ["paper", "slides"]


# ---- the recipe --------------------------------------------------------------------------- #
def _edited(tmp_path, figs, recipe, seed=0):
    run = _run(tmp_path, figs, seed)
    files = figs.edit(run / "figures" / "2c_test.png", recipe)
    fig = figs.load_kept(figs.source_of(run / "figures" / "2c_test.png"))
    r = figs.validate_recipe(recipe)
    figs._layout(fig)
    figs.apply_recipe(fig, r)
    return run, files, fig


def test_each_recipe_field_changes_exactly_its_property(tmp_path, figs):
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex
    recipe = dict(palette="colour-blind safe", cmap="magma", cmap_reverse=True,
                  panels={"0": dict(xlim=[1.2, 1.8], ylim=[1.0, 5.0], yscale="log",
                                    title="new title", xlabel="λ (µm)", legend_loc="lower right"),
                          "1": dict(clim=[0.2, 0.8])},
                  hidden_series=[[0, "TM00"]], rename=[[0, "TE00", "TE₀₀"]], letters=False,
                  font_scale=1.5, size_in=[7.0, 3.0])
    run, files, fig = _edited(tmp_path, figs, recipe)
    a, b = figs._panels(fig)
    assert tuple(a.get_xlim()) == (1.2, 1.8) and tuple(a.get_ylim()) == (1.0, 5.0)
    assert a.get_yscale() == "log" and a.get_title() == "new title" and a.get_xlabel() == "λ (µm)"
    lines = a.get_lines()
    assert to_hex(lines[0].get_color()) == "#0072b2" and not lines[1].get_visible()
    assert [t.get_text() for t in a.get_legend().get_texts()] == ["TE₀₀"]   # hidden left out
    m = b.collections[0]
    assert m.get_cmap().name == "magma_r" and tuple(m.get_clim()) == (0.2, 0.8)
    assert list(fig.get_size_inches()) == [7.0, 3.0]
    # the data of every series is untouched
    import numpy as np
    assert np.allclose(lines[1].get_ydata(), np.linspace(1, 2, 40) ** 1.5)
    plt.close(fig)
    rec = json.loads((run / "figures_edited" / "2c_test_edit.json").read_text())
    assert rec["hidden"] == [[0, "TM00"]] and rec["source"].endswith("2c_test_fig.pickle")


def test_dpi_and_formats_and_a_hidden_panel(tmp_path, figs):
    from PIL import Image
    run, files, fig = _edited(tmp_path, figs, dict(dpi=100, formats=["png", "svg"],
                                                   size_in=[4.0, 2.0], hidden_panels=[1]))
    assert {f.suffix for f in files} == {".png", ".svg", ".json"}
    assert not figs._panels(fig)[1].get_visible() if len(figs._panels(fig)) > 1 else True
    w, _ = Image.open(run / "figures_edited" / "2c_test.png").size
    assert w <= 400 + 10                                   # 4 in at 100 dpi, tight box


def test_an_empty_recipe_gives_the_base_style(tmp_path, figs):
    """The same figure, to within its crop: matplotlib's tight crop of one figure can come out
    a few pixels wider or taller from one save to the next (seen on Python 3.13), so the files
    are not compared byte for byte."""
    import struct
    run = _run(tmp_path, figs)
    figs.restyle(run, "screen")
    e = figs.edit(run / "figures" / "2c_test.png", {}, out=tmp_path / "x" / "e.png")[0]
    (we, he), (wb, hb) = (struct.unpack(">II", p.read_bytes()[16:24])
                          for p in (e, run / "figures" / "2c_test.png"))
    assert abs(we - wb) <= 0.1 * wb and abs(he - hb) <= 0.1 * hb


@pytest.mark.parametrize("bad, says", [
    (dict(panels={"0": dict(xlim=[2, 1])}), "below the maximum"),
    (dict(panels={"0": dict(ylim=[0, float("inf")])}), "not finite"),
    (dict(panels={"0": dict(xscale="log", xlim=[-1, 2])}), "positive limits"),
    (dict(panels={"7": dict(title="x")}), "panels 0-1"),
    (dict(hidden_series=[[0, "no such"]]), "no series 'no such'"),
    (dict(cmap="no such"), "not a matplotlib colour map"),
    (dict(palette="rainbow"), "palette"),
    (dict(formats=["jpg"]), "formats"),
    (dict(size_in=[50, 2]), "width 1-20"),
    (dict(base_style="poster"), "base_style"),
    (dict(colour="red"), "unknown recipe field"),
    (dict(panels={"1": dict(clim=[0, 1])}, hidden_series=[]), None),        # fine
    (dict(panels={"0": dict(clim=[0, 1])}), "no map"),
])
def test_a_bad_recipe_is_refused_with_its_reason(tmp_path, figs, bad, says):
    run = _run(tmp_path, figs)
    if says is None:
        figs.edit(run / "figures" / "2c_test.png", bad)
        return
    with pytest.raises(figs.RecipeError, match=says.replace("(", r"\(")):
        figs.edit(run / "figures" / "2c_test.png", bad)


def test_the_kept_figure_is_never_changed(tmp_path, figs):
    run = _run(tmp_path, figs)
    src = figs.source_of(run / "figures" / "2c_test.png")
    before = _sha(src), _sha(run / "figures" / "2c_test.png")
    figs.edit(src, dict(palette="greyscale", hidden_series=[[0, "TE00"]], base_style="paper"))
    assert (_sha(src), _sha(run / "figures" / "2c_test.png")) == before


def test_reapply_after_the_stage_ran_again_keeps_the_edits(tmp_path, figs):
    run = _run(tmp_path, figs, seed=0)
    figs.edit(run / "figures" / "2c_test.png",
              dict(panels={"0": dict(title="kept title")}, hidden_series=[[0, "TM00"]]))
    first = _sha(run / "figures_edited" / "2c_test.png")
    _run(tmp_path, figs, seed=3)                                  # new numbers
    notes: list = []
    figs.reapply(run, notes=notes)
    assert not notes and _sha(run / "figures_edited" / "2c_test.png") != first
    fig = figs.load_kept(figs.source_of(run / "figures" / "2c_test.png"))
    figs.apply_recipe(fig, figs.load_recipe(run / "figures_edited" / "2c_test_edit.json"))
    a = figs._panels(fig)[0]
    assert a.get_title() == "kept title" and not a.get_lines()[1].get_visible()
    assert a.get_lines()[0].get_ydata()[0] == pytest.approx(1 + 3)       # the new numbers


def test_a_figure_that_cannot_be_read_says_why(tmp_path, figs):
    run = _run(tmp_path, figs)
    src = figs.source_of(run / "figures" / "2c_test.png")
    src.write_bytes(b"not a pickle")
    with pytest.raises(figs.RecipeError, match="matplotlib .* Run its stage again"):
        figs.load_kept(src)


def test_the_command_line_edits_and_reapplies(tmp_path, figs):
    run = _run(tmp_path, figs)
    rec = tmp_path / "r.json"
    rec.write_text(json.dumps(dict(palette="greyscale")), encoding="utf-8")
    assert figs.main(["edit", str(run / "figures" / "2c_test.png"), "--recipe", str(rec),
                      "--style", "paper"]) == 0
    saved = json.loads((run / "figures_edited" / "2c_test_edit.json").read_text())
    assert saved["base_style"] == "paper"
    assert figs.main(["reapply", str(run)]) == 0
    rec.write_text(json.dumps(dict(panels={"0": dict(xlim=[3, 1])})), encoding="utf-8")
    assert figs.main(["edit", str(run / "figures" / "2c_test.png"), "--recipe", str(rec)]) == 1


def test_the_report_uses_the_edited_figure_and_names_its_recipe(tmp_path, figs):
    from types import SimpleNamespace
    from tarang.design import report
    figs.configure(styles=["paper"])
    run = _run(tmp_path, figs)
    ctx = SimpleNamespace(out=run)
    assert report._fig(ctx, run / "figures" / "2c_test.png", "t") == ["![t](figures/2c_test.png)", ""]
    figs.edit(run / "figures" / "2c_test.png", dict(palette="greyscale"))
    lines = report._fig(ctx, run / "figures" / "2c_test.png", "t")
    assert lines[0] == "![t](figures_edited/2c_test.png)"
    assert lines[2] == "*(edited: see `figures_edited/2c_test_edit.json`)*"
    # a styled figure's path (as the stages record it) finds the same edit
    assert report._fig(ctx, run / "figures_paper" / "2c_test.png", "t")[0] == lines[0]


# ---- the GUI ------------------------------------------------------------------------------ #
def test_the_editor_page_picks_a_figure_changes_a_limit_and_saves(tmp_path, figs):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    run = tmp_path / "d"
    (run / "figures").mkdir(parents=True)
    from tarang.design.config import DesignConfig
    DesignConfig().save(run / "design.toml")
    figs.save(_figure(), run / "figures" / "4b_gap_coupling.png")

    def app(run_dir):
        from pathlib import Path
        from tarang.gui import plot_editor
        plot_editor.page(Path(run_dir))

    at = AppTest.from_function(app, args=(str(run),), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    fig = run / "figures" / "4b_gap_coupling.png"
    at.checkbox(key=f"on:xlim:{fig}:0").check()
    at.run()
    at.number_input(key=f"lo:xlim:{fig}:0").set_value(1.25)
    at.checkbox(key=f"show:{fig}:0:TM00").uncheck()
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    next(b for b in at.button if b.label == "Save edited figure").click()
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    rec = json.loads((run / "figures_edited" / "4b_gap_coupling_edit.json").read_text())
    assert rec["panels"]["0"]["xlim"][0] == 1.25 and rec["hidden_series"] == [[0, "TM00"]]
    assert (run / "figures_edited" / "4b_gap_coupling.png").exists()


def test_figure_cards_show_the_edited_version_in_its_own_tab(tmp_path, figs):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    run = _run(tmp_path, figs)
    figs.edit(run / "figures" / "2c_test.png", dict(palette="greyscale"))

    def app(run_dir):
        from pathlib import Path
        from tarang.gui import guided
        run = Path(run_dir)
        guided._figure_cards(run, [run / "figures" / "2c_test.png"], "t", ["screen"])

    at = AppTest.from_function(app, args=(str(run),), default_timeout=60)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert [t.label for t in at.tabs] == ["Screen", "Edited"]


def test_edit_a_figure_is_a_view_of_the_gui():
    src = (ROOT / "tarang" / "gui" / "app.py").read_text(encoding="utf-8")
    assert '"Edit a figure"' in src and "plot_editor.page(run)" in src


def test_a_palette_recolours_named_series_only(tmp_path, figs):
    """A marker line without a name (the design wavelength, a zero line) keeps its colour."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_hex
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1], label="a")
    ax.axvline(0.5, color="0.5", ls=":")
    ax.legend()
    (tmp_path / "figures").mkdir()
    figs.save(fig, tmp_path / "figures" / "1x.png")
    k = figs.load_kept(figs.source_of(tmp_path / "figures" / "1x.png"))
    figs.apply_recipe(k, dict(palette="colour-blind safe"))
    a, guide = k.axes[0].get_lines()
    assert to_hex(a.get_color()) == "#0072b2" and to_hex(guide.get_color()) == "#808080"
    plt.close(k)


def test_a_legend_placed_beside_or_under_its_panel_stays_there_when_rebuilt(tmp_path, figs):
    """Hiding a series rebuilds the legend; one anchored outside the panel (as the paper style
    places it) keeps its place instead of flying off, which made the tight image enormous."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 3))
    for k in range(4):
        ax.plot([0, 1], [k, k + 1], label=f"s{k}")
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0))
    (tmp_path / "figures").mkdir()
    figs.save(fig, tmp_path / "figures" / "1y.png")
    src = figs.source_of(tmp_path / "figures" / "1y.png")
    import io
    from PIL import Image
    for base in ("screen", "paper"):
        plain = Image.open(io.BytesIO(figs.render(src, dict(base_style=base), dpi=50))).size
        hid = Image.open(io.BytesIO(figs.render(src, dict(base_style=base,
                                                          hidden_series=[[0, "s3"]]), dpi=50))).size
        assert hid[0] <= plain[0] * 1.1 and hid[1] <= plain[1] * 1.1, (base, plain, hid)
