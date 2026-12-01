"""The GUI's Help view: getting started, a glossary, every cited work with a link, and what
this installation is (to paste into a bug report)."""
from __future__ import annotations

try:
    import streamlit as st
except ImportError:                    # the gui extra is missing; python -m tarang.gui says how
    st = None

DOCS = "https://github.com/loqm/tarang/blob/main"
ISSUES = "https://github.com/loqm/tarang/issues"

GLOSSARY = [
    ("BOX", "The buried oxide under the core (SiO₂ on a silicon handle)."),
    ("Cladding", "What covers the core: air, or a deposited oxide."),
    ("n_eff", "Effective index of a mode: its phase velocity is c / n_eff."),
    ("n_g", "Group index: light pulses travel at c / n_g. Sets the free spectral range."),
    ("FSR", "Free spectral range: the spacing of a ring's resonances, c / (n_g · 2πR)."),
    ("D", "Group-velocity dispersion, ps/(nm·km). Anomalous (D > 0) is what bright solitons "
          "need."),
    ("D_int", "Integrated dispersion of a ring, D_int(μ) = ω_μ − ω_0 − D1·μ: how far each "
              "resonance sits from an equally spaced grid. Upward parabola: anomalous."),
    ("TE00, TM00, TM10, …", "Mode families, named from the field: the dominant field "
                            "direction (TE: in-plane, TM: vertical) and the number of nodes "
                            "across the width and the height."),
    ("A_eff", "Effective area of a mode: how tightly it is confined."),
    ("γ", "Nonlinear coefficient, 1/(W·m): how strongly the mode's own power shifts its phase. "
          "TARANG computes it full-vectorially, with each material's n₂."),
    ("n₂", "Kerr index of a material, m²/W."),
    ("Q_i, Q_c, Q_L", "Intrinsic (loss), coupling and loaded quality factors of a resonance; "
                      "1/Q_L = 1/Q_i + 1/Q_c."),
    ("Critical coupling", "Q_c = Q_i: the deepest resonance dip. Over-coupling (Q_c < Q_i) "
                          "sends more comb power out to the bus."),
    ("Threshold power", "The pump power at which the ring starts to oscillate parametrically "
                        "(the first comb lines)."),
    ("Grating coupler", "A periodic etch that sends light up to a fibre; uniform, apodised "
                        "(teeth that change along it) or focusing (curved teeth)."),
    ("Edge coupler", "A taper to the polished chip edge, for a lensed fibre."),
    ("MFD", "Mode-field diameter of a fibre's beam."),
    ("Grid snapping", "The solver's grid lines placed on the core's edges; TARANG averages two "
                      "grids one nanometre apart, so its numbers do not depend on where the "
                      "grid happens to fall."),
    ("FlexCredit (FC)", "Tidy3D's unit of cloud cost. Every cloud step is priced before it "
                        "runs, and runs only within your limits."),
    ("Kept figure", "Each figure kept as drawn (<name>_fig.pickle), so it can be redrawn in "
                    "another style without running anything."),
]


def page() -> None:
    from tarang import info
    st.title("Help")
    tabs = st.tabs(["Getting started", "Glossary", "References", "About and problems"])
    with tabs[0]:
        st.markdown(f"""
**A design, step by step.** Choose **New design** on the left (or open one), then follow the
steps of **Guided design**:

1. **What to design:** a ring for a comb or test waveguides; grating or edge couplers; the
   wavelength, film, materials and cross-section shape.
2. **Materials** and **Cross-section:** local and free. The map shows where the dispersion is
   anomalous and single-mode; you choose the core.
3. **Ring**, **Ring–bus gap**, **Grating coupler**, …: the cloud steps are priced before they
   run (**Estimate cost**), and stop at your FlexCredit limits.
4. **Report and downloads:** the report, every figure with its numbers, the GDS layout, the
   LLE inputs and a benchmark pack for other solvers.

Every **?** beside a box explains it. Each figure says what it shows and why it is there; the
the **figure style** boxes above the figures draw them for a paper, your journal or slides
(several at once), free; **Edit a figure** (under View) changes the colours, limits, series,
labels and size of one figure for the report and your paper, without changing its numbers.

**More:** [User guide]({DOCS}/docs/USER_GUIDE.md) · [README]({DOCS}/Readme.md) ·
[Changelog]({DOCS}/CHANGELOG.md) · [Validation]({DOCS}/validation/README.md)
""")
    with tabs[1]:
        for term, text in GLOSSARY:
            st.markdown(f"**{term}**: {text}")
    with tabs[2]:
        st.caption("Every work TARANG takes a number, a model or a method from. The links open "
                   "the paper (DOI, publisher, arXiv or an open copy); a few older papers open a "
                   "search for them.")
        for g in info.references():
            st.markdown(f"##### {g['name']}")
            for r in g["refs"]:
                st.markdown(f"- [{r['cite']}]({r['url']})  \n  <small>Used for: {r['used_for']}"
                            "</small>", unsafe_allow_html=True)
    with tabs[3]:
        env = info.environment()
        st.markdown("**This installation**")
        st.code(info.as_text(env), language=None)
        missing = [k for k, v in env["optional"].items() if not v["installed"]]
        if missing:
            st.caption("Not installed (optional): " + ", ".join(missing) + ".")
        st.markdown(f"""
**A problem?** Open an issue at [{ISSUES}]({ISSUES}) with what you did, what you expected,
what happened, and the box above (it never shows your API key). For a design, the `log.txt`
and `design.toml` of its folder help most.

**Cite TARANG** with the paper (CITATION.cff in the repository): see References.

TARANG is MIT-licensed. The FDTD solver it uses runs in Flexcompute's Tidy3D cloud and needs
your own Tidy3D account; the local mode solver does not.
""")
