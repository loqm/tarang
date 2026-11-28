"""What this TARANG installation is, and what it cites.

    python -m tarang.info               # versions, optional parts, Tidy3D key, folders
    python -m tarang.info --references  # every work TARANG takes a number or a method from

The first is what to paste into a bug report (it never prints the API key itself); the GUI
shows both under Help. ``environment()`` and ``references()`` return them as data.
"""
from __future__ import annotations

import json
import platform
import sys
from importlib import metadata, resources
from typing import Optional

#: optional parts of TARANG: (import name, pip extra, what it gives)
OPTIONAL = [("gdstk", "layout", "GDS layout export"),
            ("streamlit", "gui", "the GUI (python -m tarang.gui)"),
            ("pymultinest", "multinest", "the MultiNest backend (Linux/macOS)"),
            ("getdist", "plots", "corner plots")]
CORE = ["tidy3d", "numpy", "pandas", "matplotlib", "pydantic", "dynesty", "pillow"]


def _version(dist: str) -> Optional[str]:
    try:
        return metadata.version(dist)
    except metadata.PackageNotFoundError:
        return None


def environment() -> dict:
    """Versions, the optional parts installed, whether a Tidy3D API key is set (and where
    from, never the key), and the folders TARANG uses."""
    import tarang
    out = dict(tarang=tarang.__version__, python=sys.version.split()[0],
               platform=f"{platform.system()} {platform.release()} ({platform.machine()})",
               executable=sys.executable,
               packages={d: _version(d) for d in CORE})
    out["optional"] = {name: dict(installed=_version(name) is not None, extra=extra, gives=what,
                                  version=_version(name))
                       for name, extra, what in OPTIONAL}
    try:
        from tarang.utilities.cloud_run import api_key_source
        out["tidy3d_api_key"] = api_key_source() or "not set"
    except Exception as err:                                  # noqa: BLE001
        out["tidy3d_api_key"] = f"unknown ({type(err).__name__})"
    try:
        from tarang.media.medium_helper import FITTED_DIR
        out["material_cache"] = str(FITTED_DIR)
    except Exception:                                         # noqa: BLE001
        pass
    return out


def references() -> list[dict]:
    """[{name, refs: [{key, cite, url, used_for}]}], from tarang/references.json."""
    text = (resources.files("tarang") / "references.json").read_text(encoding="utf-8")
    return json.loads(text)["groups"]


def as_text(env: Optional[dict] = None) -> str:
    """The environment as plain text (for a bug report)."""
    e = env or environment()
    lines = [f"TARANG {e['tarang']}  |  Python {e['python']}  |  {e['platform']}",
             "  " + ", ".join(f"{k} {v or 'MISSING'}" for k, v in e["packages"].items()),
             "  optional: " + ", ".join(
                 f"{k} {v['version']}" if v["installed"] else f"{k} not installed "
                 f"(pip install \"tarang-photonics[{v['extra']}]\")"
                 for k, v in e["optional"].items()),
             f"  Tidy3D API key: {e['tidy3d_api_key']}"]
    if e.get("material_cache"):
        lines.append(f"  material cache: {e['material_cache']}")
    return "\n".join(lines)


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="python -m tarang.info", description=__doc__.split("\n\n")[0])
    ap.add_argument("--references", action="store_true", help="list the cited works")
    ap.add_argument("--json", action="store_true", help="as JSON")
    a = ap.parse_args(argv)
    if a.references:
        groups = references()
        if a.json:
            print(json.dumps(groups, indent=1, ensure_ascii=False))
        else:
            for g in groups:
                print(f"\n{g['name']}")
                for r in g["refs"]:
                    print(f"  - {r['cite']}\n    {r['url']}\n    used for: {r['used_for']}")
        return 0
    print(json.dumps(environment(), indent=1) if a.json else as_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
