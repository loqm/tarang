"""v0.2.0, phase E: the GUI's material pickers and cross-section shape panel (with its live
drawing of the stack), and the material-neutral labels (audit items L1-L10, V5, H5)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))


# ---- the wizard's helpers (no Streamlit) ------------------------------------------------- #
def test_material_options_and_captions():
    from tarang.gui import wizard as wz
    core = wz.material_options("core")
    assert "si3n4" in core and "ta2o5" in core and "air" not in core and core[-1] == wz.OTHER
    assert wz.material_options("cladding")[:2] == ["air", "sio2"]
    assert wz.material_options("box")[0] == "sio2"
    cap = wz.material_caption("ta2o5", 1.064)
    assert "n = 2.075" in cap and "6.2e-19" in cap and "outside" not in cap
    assert "outside" in wz.material_caption("gap", 0.5)                # below GaP's window
    assert "from your settings" in wz.material_caption("mine.csv", 1.55)
    assert wz.material_caption("air", 1.55).startswith("Air")


def test_shapes_round_trip_and_leave_nothing_behind():
    from tarang.design.config import DesignConfig
    from tarang.gui import wizard as wz
    c = DesignConfig()
    assert wz.shape_of(c) == "strip"
    v = wz.shape_values("recess", dict(box_recess_um=0.3, box_undercut_um=0.1, slab_um=0.2))
    assert v["stack.slab_um"] == 0.0 and v["stack.box_recess_um"] == 0.3
    for k, x in v.items():
        setattr(c.stack, k.split(".")[1], x)
    assert wz.shape_of(c) == "recess"
    for shape, given in (("rib", dict(slab_um=0.1)), ("pedestal", dict(slab_um=0.1, slab_width_um=3.0))):
        for k, x in wz.shape_values(shape, given).items():
            setattr(c.stack, k.split(".")[1], x)
        assert wz.shape_of(c) == shape and c.stack.box_recess_um == 0.0
    assert wz.shape_values("strip", dict(slab_um=0.3)) == wz.shape_values("strip", {})
    assert wz.shape_problem(wz.shape_values("strip", {}), 0.7, 1.0, 4.0) == ""
    assert "undercut" in wz.shape_problem(
        wz.shape_values("recess", dict(box_recess_um=0.3, box_undercut_um=0.6)), 0.7, 1.0, 4.0)
    assert "thinner" in wz.shape_problem(wz.shape_values("rib", dict(slab_um=0.8)), 0.7, 1.0, 4.0)


def test_cross_section_drawing_follows_the_profile():
    from tarang.gui import illustrations as il
    from tarang.waveguide.dispersion_mapping.profile import Profile
    plain = il.cross_section(0.4, 1.2, 4.0, "air", "ta2o5", "sio2")
    assert "Ta₂O₅" in plain and "recess" not in plain and "slab" not in plain
    rec = il.cross_section(0.4, 1.2, 4.0, "air", "si3n4", "sio2",
                           Profile(recess_um=0.3, undercut_um=0.1, pedestal="ta2o5"))
    assert "recess 300 nm, undercut 100 nm, Ta₂O₅ pedestal" in rec
    rib = il.cross_section(0.4, 1.2, 4.0, "sio2", "gap", "sio2", Profile(slab_um=0.1))
    assert "slab 100 nm" in rib and "GaP" in rib
    assert "Si₃N₄" not in il.materials("gap", "sio2", 1.55)
    assert "GaP" in il.materials("gap", "sio2", 1.55)


# ---- the start step on screen ------------------------------------------------------------ #
def _start(tmp_path, run=None):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    from test_phase13 import _saved_design
    import tarang.gui.app as app
    run = run or _saved_design(tmp_path)
    at = AppTest.from_file(app.__file__, default_timeout=120)
    at.session_state["root"] = str(tmp_path)
    at.session_state[f"step:{run}"] = "start"
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at, run


def _save(at):
    next(b for b in at.button if b.label == "Save and continue").click()
    at.run()
    assert not at.exception, [e.value for e in at.exception]


def test_start_step_picks_materials_from_the_registry(tmp_path):
    from tarang.gui import data
    at, run = _start(tmp_path)
    core = at.selectbox(key=f"mat:core:{run}")
    assert core.value == "si3n4"
    assert any("Stoichiometric Si3N4" in c.value for c in at.caption)
    core.set_value("ta2o5")
    at.run()
    assert any("Tantala" in c.value and "n2 = 6.2e-19" in c.value for c in at.caption)
    _save(at)
    assert data.load_config(run).materials.core == "ta2o5"


def test_start_step_takes_a_typed_material(tmp_path):
    from tarang.gui import data, wizard as wz
    at, run = _start(tmp_path)
    at.selectbox(key=f"mat:box:{run}").set_value(wz.OTHER)
    at.run()
    at.text_input(key=f"mat-other:box:{run}").set_value("sio2_nyakuchena")
    at.run()
    _save(at)
    assert data.load_config(run).materials.box == "sio2_nyakuchena"


def test_shape_panel_draws_checks_and_saves_the_stack(tmp_path):
    from tarang.gui import data
    at, run = _start(tmp_path)
    assert at.radio(key=f"shape:{run}").value == "strip"
    at.radio(key=f"shape:{run}").set_value("recess")
    at.run()
    at.number_input(key=f"rec:{run}").set_value(0.3)
    at.number_input(key=f"und:{run}").set_value(5.0)                 # removes the pedestal
    at.run()
    assert any("cannot be built" in e.value for e in at.error)
    assert next(b for b in at.button if b.label == "Save and continue").disabled
    at.number_input(key=f"und:{run}").set_value(0.1)
    at.run()
    assert not any("cannot be built" in e.value for e in at.error)
    drawn = [m.value for m in at.markdown if "data:image/svg+xml" in m.value]
    assert drawn                                                      # the live drawing
    _save(at)
    st = data.load_config(run).stack
    assert (st.box_recess_um, st.box_undercut_um, st.slab_um) == (0.3, 0.1, 0.0)
    # back to a plain strip: every profile setting is cleared
    at, run = _start(tmp_path, run)
    assert at.radio(key=f"shape:{run}").value == "recess"
    at.radio(key=f"shape:{run}").set_value("strip")
    at.run()
    _save(at)
    st = data.load_config(run).stack
    assert (st.box_recess_um, st.box_undercut_um, st.pedestal_material) == (0.0, 0.0, "")


# ---- neutral text ------------------------------------------------------------------------ #
def test_no_si3n4_labels_left_where_the_audit_found_them():
    root = Path(__file__).resolve().parents[1] / "tarang"
    gone = {"gui/app.py": "SiN microring design", "gui/measured.py": "nitride film",
            "waveguide/waveguide.py": "SiN Waveguide", "design/benchmark.py": "Si3N4 film on the",
            "design/focus.py": "blue: Si3N4", "design/taper.py": "(Si3N4 on the BOX",
            "grating_coupler/grating_coupler.py": "/ SiN core",
            "grating_coupler/nested_sampler.py": "SiN/Silicon",
            "geometries/grating_coupler.py": "the SiN grating coupler",
            "waveguide/dispersion_mapping/sweep.py": "SiN thickness",
            "waveguide/dispersion_mapping/convergence.py": "N_SIN_1550",
            "gui/illustrations.py": "Si₃N₄  n ≈ 2.0"}
    left = [f for f, text in gone.items() if text in (root / f).read_text(encoding="utf-8")]
    assert left == []


def test_absorption_note_follows_the_material_family():
    from tarang.design.assumptions import absorption_note
    assert "N-H" in absorption_note("si3n4")
    assert "N-H" not in absorption_note("ta2o5") and "oxygen" in absorption_note("ta2o5")
    assert "etched surfaces" in absorption_note("gap")
    assert absorption_note("mine.csv") == "Use the absorption measured on your film."


# ---- figures: any style, from the same data; cards that say why ------------------------- #
@pytest.fixture
def kept(monkeypatch):
    """Figures kept with their numbers (the test suite turns that off by default)."""
    from tarang import figures as figs
    monkeypatch.setitem(figs.SETTINGS, "data", True)
    monkeypatch.setitem(figs.SETTINGS, "style", "screen")


def _run_with_figures(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from tarang import figures as figs
    from tarang.design.config import DesignConfig
    from tarang.design import visuals
    run = tmp_path / "d"
    run.mkdir()
    DesignConfig().save(run / "design.toml")
    for name in ("4b_gap_coupling", "map7_group_index", "conv_H700_W1000"):
        fig, ax = plt.subplots(figsize=(8, 5))
        for k, c in enumerate(visuals.PALETTE[:3]):
            ax.plot([0, 1, 2], [k, k + 1, k], color=c, label=f"s{k}")
        ax.legend()
        ax.set_title("A title long enough to move to the caption")
        figs.save(fig, run / "figures" / f"{name}.png")
    return run


def test_restyle_redraws_kept_figures_in_every_style(tmp_path, kept):
    from PIL import Image
    from tarang import figures as figs
    run = _run_with_figures(tmp_path)
    assert len(figs.sources(run)) == 3
    for style, w in (("paper", 3.5), ("custom", 3.3), ("slides", 6.0)):
        out = figs.restyle(run, style, formats=["png"], dpi=100, widths=(3.3, 6.9))
        assert len(out) == 3 and all(figs.STYLE_SPECS[style]["folder"] in str(p) for p in out)
        assert Image.open(out[0]).size[0] / 100 <= w + 0.02
    assert figs.sources(run) == figs.sources(run)           # styled folders are not sources
    assert (run / "figures_paper" / "4b_gap_coupling_meta.json").exists()


def test_restyle_command_line(tmp_path, kept):
    from tarang import figures as figs
    run = _run_with_figures(tmp_path)
    assert figs.main(["restyle", str(run), "--style", "slides"]) == 0
    assert len(list((run / "figures_slides").glob("*.png"))) == 3
    empty = tmp_path / "old"
    empty.mkdir()
    assert figs.main(["restyle", str(empty), "--style", "paper"]) == 1


def test_a_styled_run_keeps_the_screen_figure_for_the_gui(tmp_path, monkeypatch, kept):
    import matplotlib.pyplot as plt
    from tarang import figures as figs
    monkeypatch.setitem(figs.SETTINGS, "style", "slides")
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1], label="a")
    figs.save(fig, tmp_path / "figures" / "x.png")
    assert (tmp_path / "figures" / "x.png").exists()             # shown by the GUI
    assert (tmp_path / "figures_slides" / "x.png").exists()
    assert (tmp_path / "figures" / "x_fig.pickle").exists()


def test_every_design_figure_has_a_note():
    from tarang.gui import figure_notes as fn
    names = ["1_materials", "2_stack", "2_cross_section", "2b_mode_profiles", "3b_bent_mode",
             "4a_gap_geometry", "4b_gap_coupling", "4c_gap_supermodes", "4d_gap_field",
             "5a_grating_geometry", "5d_grating_spectrum", "6_layout", "7a_coupling_vs_wavelength",
             "7c_loss_budget", "8b_taper_length", "9a_apodise_design", "10a_focusing_landscape",
             "11a_device_spectrum", "11b_device_resonances", "12c_edge_3d", "design_map",
             "map1_dispersion_D", "map11_mode_families", "conv_H700_W1000", "compare_Dint",
             "finalists_comparison", "D_vs_width"]
    for n in names:
        title, what, why = fn.note(n + ".png")
        assert what and why, n
    assert fn.note("map11_mode_families.png")[0] == "Guided modes by family"
    assert fn.note("whatever.png") == ("whatever", "", "")


def test_figure_cards_and_style_bar_on_screen(tmp_path, kept):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    run = _run_with_figures(tmp_path)

    def app(run_dir):
        from pathlib import Path
        from tarang.gui import guided
        run = Path(run_dir)
        style = guided.figure_style_bar(run, "t")
        guided._figure_cards(run, sorted((run / "figures").glob("*.png")), "t", style)

    at = AppTest.from_function(app, args=(str(run),), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    texts = " ".join(m.value for m in at.markdown)
    assert "Coupling against gap" in texts and "Why" in texts and "Jump to" not in texts
    from tarang.design.config import figure_styles
    from tarang.gui import data
    # v0.3.0: styles are check boxes; a new design has screen and paper ticked
    assert at.checkbox(key=f"figstyle:screen:t:{run}").disabled        # always drawn
    assert at.checkbox(key=f"figstyle:paper:t:{run}").value
    at.checkbox(key=f"figstyle:paper:t:{run}").uncheck()
    at.run()
    assert figure_styles(data.load_config(run)) == ["screen"]
    assert len(at.button) == 0                                # screen only: nothing to redraw
    at.checkbox(key=f"figstyle:paper:t:{run}").check()
    at.checkbox(key=f"figstyle:slides:t:{run}").check()
    at.run()
    assert figure_styles(data.load_config(run)) == ["screen", "paper", "slides"]
    next(b for b in at.button if b.label == "Redraw 3 figures in 2 styles").click()
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert len(list((run / "figures_paper").glob("*.png"))) == 3
    assert len(list((run / "figures_slides").glob("*.png"))) == 3
    assert len(at.tabs) == 9                       # each card: screen, paper and slides tabs
    assert any("Caption" in c.value for c in at.caption)      # the paper caption is shown


# ---- help on every box; references; the installation report ---------------------------- #
def test_every_gui_input_explains_itself():
    """Each input, choice and check box of the GUI has a (?) help text."""
    import ast
    root = Path(__file__).resolve().parents[1] / "tarang" / "gui"
    inputs = {"text_input", "number_input", "selectbox", "radio", "checkbox", "multiselect",
              "slider", "toggle", "text_area", "select_slider", "date_input", "file_uploader",
              "data_editor"}
    missing = []
    for f in sorted(root.glob("*.py")):
        for n in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) \
                    and n.func.attr in inputs and not any(k.arg == "help" for k in n.keywords):
                if n.func.attr == "data_editor" and any(k.arg == "column_config"
                                                        for k in n.keywords):
                    continue                                 # its columns carry the help
                missing.append(f"{f.name}:{n.lineno} {n.func.attr}")
    assert missing == []


def test_references_are_complete_and_linked():
    import json
    from tarang import info
    groups = info.references()
    refs = [r for g in groups for r in g["refs"]]
    keys = [r["key"] for r in refs]
    assert len(keys) == len(set(keys)) and len(refs) > 25
    for r in refs:
        assert r["url"].startswith("https://") and r["cite"] and r["used_for"], r["key"]
    text = " ".join(r["cite"] + " " + r["url"] for r in refs)
    # every DOI the material registry and the assumptions cite is listed
    root = Path(__file__).resolve().parents[1] / "tarang"
    import re
    cited = set(re.findall(r"10\.\d{4,5}/[A-Za-z0-9._-]*[A-Za-z0-9]",
                           (root / "media" / "materials.json").read_text(encoding="utf-8")
                           + (root / "design" / "assumptions.py").read_text(encoding="utf-8")
                           + (root / "media" / "data" / "SOURCES.md").read_text(encoding="utf-8")))
    assert {d for d in cited if d not in text} == set()
    for author in ("Afshar", "Marchetti", "Regener", "Van Laere", "Waldhäusl", "Moille",
                   "Black", "Wei", "Gehrsitz", "Jung", "Wilson", "Chang"):
        assert author in text, author
    assert json.loads((root / "references.json").read_text(encoding="utf-8"))["_about"]


def test_installation_report_never_shows_the_key(monkeypatch):
    from tarang import info
    monkeypatch.setenv("SIMCLOUD_APIKEY", "secret-key-123")
    text = info.as_text()
    assert "secret-key-123" not in text and "TARANG" in text and "tidy3d" in text
    assert info.main(["--references"]) == 0


def test_shipped_example_designs_match_the_examples_folder():
    from tarang.design import templates_dir
    root = Path(__file__).resolve().parents[1]
    examples = sorted(p.name for p in (root / "examples").glob("design_*.toml"))
    assert examples == sorted(p.name for p in templates_dir().glob("design_*.toml"))
    assert {"design_sin1550.toml", "design_sin780.toml", "design_ta2o5_1064.toml",
            "design_sin1550_rib.toml"} <= set(examples)
    for f in examples:
        assert (templates_dir() / f).read_bytes() == (root / "examples" / f).read_bytes()


def test_help_view_shows_references_and_the_installation(tmp_path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    import tarang.gui.app as app
    at = AppTest.from_file(app.__file__, default_timeout=120)
    at.session_state["root"] = str(tmp_path)                  # no design yet: Help still opens
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert at.radio(key="mode").options == ["Help"]
    text = " ".join(m.value for m in at.markdown)
    assert "Afshar" in text and "https://doi.org/10.1364/OE.17.002298" in text
    assert any("TARANG" in c.value for c in at.code)
