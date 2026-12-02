# Literature comparison for TARANG v0.3.0: provenance

What produced the results in this folder (merged from `_literature_v030_a` and `_literature_v030_b`).

| Item | Value |
|---|---|
| TARANG code | main at `b7f2bf7` (Merge pull request #42), the v0.3.0 code before its version number was raised (the version string then read 0.2.0); the release commit adds the version number, progress reporting, saved provenance and table wording, none of which changes a result |
| Tidy3D | 2.12.0, local mode solver, no tidy3d-extras |
| Machine | Divyanshu's laptop: Intel Core 5 120U (10 cores, 12 threads, 15 W), 16 GB RAM, Windows, conda environment `tarang` |
| Mesh | `--steps 70` (70 steps per wavelength) for every row, overriding the per-row `steps` in `papers.csv` |
| Dispersive-wave rows | `--dw-points 60` (60 wavelengths) |
| Rows | all 19 rows of `validation/literature/papers.csv` at `b7f2bf7` |
| Date | started 2026-12-01 12:13 IST, finished 2026-12-02 12:58 IST |

## The runs

Two PowerShell windows, side by side (each solve uses one CPU core; separate output folders so the two runs do not overwrite each other):

**Window A** (`_literature_v030_a`), started 12:16 IST:

    python validation/literature/compare.py --steps 70 --out design_runs\_literature_v030_a --only liu2021_aln,fergestad2023_TE_w800,fergestad2023_TE_w1850,fergestad2023_TM_w800,fergestad2023_TM_w1850

**Window B** (`_literature_v030_b`), started 12:13 IST, Part 1 then Part 3:

    python validation/literature/compare.py --steps 70 --out design_runs\_literature_v030_b --only liu2018_A_TE,liu2018_A_TM,liu2018_B_TE,liu2021_TE,karpov2018_TE,karpov2018_TM,moille2024_TM,wilson2020_mode,wilson2020_gamma,chang2020_aeff,chang2020_d2,zhang2026_d2
    python validation/literature/compare.py --steps 70 --dw-points 60 --out design_runs\_literature_v030_b --only black2021_1550,black2021_1064

## Row times (IST, 2026-12-01 unless marked 2 Dec; from the logs' write times, so rows that ended between two checks are grouped)

| Window | Rows | Started | Finished | Took |
|---|---|---|---|---|
| A | liu2021_aln | 12:16 | 15:44 | 3 h 28 min |
| A | fergestad2023 TE_w800, TE_w1850, TM_w800 | 15:44 | 19:54 | 4 h 10 min |
| A | fergestad2023 TM_w1850 | 19:54 | 21:55 | 2 h 01 min (includes about 20 min of sleep) |
| A | **window A finished: 2 of 5 rows agree or are consistent** | 12:16 | 21:55 | 9 h 39 min |
| B | liu2018_A_TE, liu2018_A_TM | 12:13 | 13:12 | 59 min |
| B | liu2018_B_TE, liu2021_TE | 13:12 | 14:54 | 1 h 42 min |
| B | karpov2018_TE, karpov2018_TM | 14:54 | 18:38 | 3 h 44 min |
| B | moille2024_TM, wilson2020_mode, wilson2020_gamma, chang2020_aeff | 18:38 | 20:35 | 1 h 57 min |
| B | chang2020_d2 | 20:35 | 21:30 | 55 min |
| B | zhang2026_d2 | 21:30 | 23:53 | 2 h 23 min |
| B | **Part 1 finished: 11 of 12 rows agree or are consistent** | 12:13 | 23:53 | 11 h 40 min |
| B | black2021_1550 (Part 3; 4 options) | 23:54 | 02:34 (2 Dec) | 2 h 40 min |
| B | black2021_1064 (Part 3; 8 options) | 02:34 (2 Dec) | 12:58 (2 Dec) | 10 h 24 min |
| B | **window B finished: 11 of 14 rows agree or are consistent** | 12:13 | 12:58 (2 Dec) | 24 h 45 min |
| A + B | **all 19 rows: 13 of 19 agree or are consistent (isotropic 11 of 14, crystals 2 of 5)** | 12:13 | 12:58 (2 Dec) | 24 h 45 min |

Both runs shared the laptop's 15 W power budget, so the times are longer than either would take alone.
The laptop may be put to sleep during the run (lid closed while moving it); sleep pauses the solves and adds to the times, it does not change the numbers.

## Earlier numbers

Earlier check runs at a lower mesh (40-50 steps per wavelength), made while the code was being written, are superseded by this run; every row's verdict here matches them, and the values moved by a few percent at most.
