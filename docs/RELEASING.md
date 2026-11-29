# Releasing TARANG

A release is a tag on `main` and a GitHub release with the wheel built by CI (archived on
Zenodo when its GitHub integration is on, section 3). Publishing on PyPI is a separate,
later step (section 4).

## 1. Before any release

1. `main` is green on GitHub: lint, Linux and Windows on Python 3.11 to 3.13, MultiNest,
   and the package job (which installs the built wheel in a clean environment and runs
   `tests/installed_smoke.py`).
2. `tarang/__init__.py` `__version__`, `CITATION.cff` `version` and `date-released`, and
   the top entry of `CHANGELOG.md` (`## [x.y.z] - date`) agree; `tests/test_docs.py`
   checks this. The `[Unreleased]` heading stays above it, empty, with the compare links
   at the end of the changelog updated.
3. The full test suite passes on both systems (`python -m pytest -q`), and the stage keys
   of existing designs are unchanged unless the changelog says why they change.

## 2. Tag and GitHub release

```bash
git checkout main
git pull
git tag -a vX.Y.Z -m "TARANG X.Y.Z"
git push origin vX.Y.Z
```

On GitHub: **Releases → Draft a new release**, choose the tag, paste the changelog section.
The wheel and sdist of the commit are on its CI run's page (**Actions → the run →
Artifacts → tarang-dist**); attach them to the release. Anyone can then install from the
wheel (`pip install tarang_photonics-X.Y.Z-py3-none-any.whl`) or from the repository
(`pip install -e ".[plots,layout,gui]"`).

A tag is never moved. A fix after a tag is a new version.

## 3. Zenodo: the software and a paper's data

Two different Zenodo records:

- **The software.** If Zenodo's GitHub integration is switched on for `loqm/tarang` (by the
  repository owner, in Zenodo's GitHub settings), publishing a GitHub release archives it
  automatically as a new version of the same record, with its own version DOI. Nothing
  else to do; check the record's title, authors, version and licence against
  `CITATION.cff`. Without the integration, upload the release's source archive by hand
  (**New upload**, type *Software*) when a paper needs a DOI for it.
- **A paper's data record** (the data and scripts behind its figures): a separate upload,
  made or updated as a new version by its owner once the paper's draft and figures are
  final, just before submission.

Add the software's version DOI to `CITATION.cff` (`identifiers`) and to the README's
citation section in a small pull request.

## 4. PyPI (later)

1. Check the name is free on PyPI (`tarang-photonics`), then try TestPyPI first:

   ```bash
   python -m pip install --upgrade build twine
   python -m build
   python -m twine check --strict dist/*
   python -m twine upload --repository testpypi dist/*
   pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple tarang-photonics
   ```

2. Upload to PyPI (an account with two-factor authentication; or a GitHub "trusted
   publisher" workflow, which needs no stored token): `python -m twine upload dist/*`.
3. Anyone can then install with `pip install tarang-photonics` (extras as in the README,
   e.g. `pip install "tarang-photonics[layout,gui]"`). Update the README's installation
   section accordingly.

A version on PyPI can never be replaced, only followed by a new one.
