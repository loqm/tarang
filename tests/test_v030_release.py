"""v0.3.0 release: the literature comparison shows its progress and records what produced
each result."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation" / "literature"))


def test_the_version_is_the_same_everywhere():
    import tarang
    v = tarang.__version__
    assert re.fullmatch(r"0\.3\.\d+", v)
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert re.search(rf"^version: {re.escape(v)}$", cff, re.M)
    log = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"## [{v}] - " in log and f"[{v}]: https://github.com/loqm/tarang/compare/v" in log
    assert f"[Unreleased]: https://github.com/loqm/tarang/compare/v{v}...HEAD" in log
    assert "[0.3.0]: https://github.com/loqm/tarang/compare/v0.2.0...v0.3.0" in log
    assert "elivery" not in log.split("## [0.2.0]")[0]          # no working-step labels


def test_progress_lines_are_time_stamped_and_name_each_solve(capsys):
    import compare
    compare.log("row 1/2 x: started")
    assert re.fullmatch(r"\[\d\d:\d\d:\d\d\] row 1/2 x: started\n", capsys.readouterr().out)
    s = dict(H=0.8)
    assert compare._variant(s=s) == "nominal"
    assert compare._variant(H=0.79, s=s) == "film -10 nm"
    assert compare._variant(n_shift=0.01, s=s) == "core index +0.010"
    assert compare._minutes(90) == "1.5 min" and compare._minutes(7200) == "2.0 h"


def test_each_saved_row_records_what_produced_it(tmp_path, monkeypatch, capsys):
    import compare
    import tarang

    def fake(row, steps):
        compare.log("  option 1/1 (as stated): started")
        return dict(id=row["id"], platform="", reference=row["reference"], kind=row["kind"],
                    reference_kind="", stated="", not_stated="", assumptions="",
                    results=[dict(option={}, quantity="q", ok=True)], outcome="agrees", ok=True)
    monkeypatch.setattr(compare, "compare_row", fake)
    monkeypatch.setattr(compare, "table_md", lambda res: "table\n")
    monkeypatch.setattr(compare, "parity_figure", lambda res, path: None)
    monkeypatch.setattr(compare, "_fmt_paper", lambda x, r: "p")
    monkeypatch.setattr(compare, "_fmt_result", lambda r: "t")
    ids = [r["id"] for r in compare.read_papers()][:2]
    assert compare.main(["--steps", "33", "--dw-points", "17", "--out", str(tmp_path),
                         "--only", ",".join(ids)]) == 0
    out = capsys.readouterr().out
    assert re.search(rf"row 1/2 {ids[0]}: .*: started", out)
    assert re.search(rf"row 1/2 {ids[0]}: done in .* -> agrees; 1 row left, roughly", out)
    assert re.search(r"row 2/2 .*all 2 rows done in", out)
    saved = json.loads((tmp_path / "literature_comparison.json").read_text(encoding="utf-8"))
    run = saved[0]["run"]
    assert run["tarang"] == tarang.__version__ and run["steps"] == 33 and run["dw_points"] == 17
    assert {"tidy3d", "python", "machine", "commit", "started", "finished", "seconds"} <= set(run)


def test_the_broadband_solver_reports_its_chunks():
    import inspect
    from tarang.waveguide.dispersion_mapping import broadband
    assert "progress" in inspect.signature(broadband.solve_profile).parameters


def test_dispersive_waves_are_shown_as_found():
    """One wave or none is said so, not repeated against each of the paper's values."""
    import compare
    base = dict(quantity="dispersive waves (THz)", fsr_tarang_GHz=1008.9)
    assert compare._fmt_result(dict(base, tarang=[294.8], matched=[[134.9, 294.8], [270.1, 294.8]])) \
        == "294.8 THz (one dispersive wave); FSR 1008.9 GHz"
    assert compare._fmt_result(dict(base, tarang=[], matched=[[134.9, None], [270.1, None]])) \
        == "no dispersive wave in the band; FSR 1008.9 GHz"
    assert compare._fmt_result(dict(base, tarang=[169.3, 222.8])) == "169.3, 222.8 THz; FSR 1008.9 GHz"


def test_the_worker_pool_gives_the_serial_results(monkeypatch):
    """--workers runs a row's options (or its band's solves) side by side: same results, in
    the same order, as one process (a thread pool stands in for the process pool here)."""
    from concurrent.futures import ThreadPoolExecutor
    import compare
    calls = []

    def fake_solve(s, steps, H=None, n_shift=0.0, W=None):
        calls.append((H, n_shift, W))
        return dict(beta2_TE0=-50.0 + 100 * n_shift + (H or s["H"]), ng_TE0=2.1, mix_TE0=0.01)
    monkeypatch.setattr(compare, "_solve", fake_solve)
    s = dict(H=0.8, mode="TE00", fsr=0.0, R=0.0)
    kws = [{}, dict(H=0.79), dict(H=0.81), dict(n_shift=-0.01), dict(n_shift=0.01)]
    serial = compare._solve_many(s, 70, kws)
    monkeypatch.setattr(compare, "POOL", ThreadPoolExecutor(max_workers=3))
    try:
        pooled = compare._solve_many(s, 70, kws)
    finally:
        compare.POOL.shutdown()
        monkeypatch.setattr(compare, "POOL", None)
    assert pooled == serial and len(calls) == 10


def test_the_worker_pool_option_is_offered():
    import compare
    import inspect
    src = inspect.getsource(compare.main)
    assert '"--workers"' in src and "BrokenProcessPool" in inspect.getsource(compare._row)
    compare._init_worker(42)
    assert compare.DW_POINTS == 42 and compare.POOL is None
    compare._init_worker(60)
