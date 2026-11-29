# Security

**Your Tidy3D API key.** TARANG reads it from Tidy3D's own configuration or the
`SIMCLOUD_APIKEY` environment variable; TARANG does not write it into a design folder, a
log, a report or `python -m tarang.info` (which says only where the key comes from). Do not
commit it, and run a secret scanner (such as gitleaks, configured by `.gitleaksignore`) before
publishing a fork.

**Kept figures are pickles.** From v0.2.0 each figure is also kept as drawn
(`<name>_fig.pickle`), so it can be redrawn in another style. Loading a pickle can run code:
redraw (`python -m tarang.figures restyle`, or the GUI's **Redraw**) only design folders you
made yourself. Kept figures are left out of the design zip and the benchmark pack.

**Cloud spending.** Every cloud simulation is priced before it runs and stops at the limits
in the design (`run.max_cost_per_run`, `run.max_total_cost`).

**Reporting a vulnerability.** Please do not open a public issue. Use GitHub's private
vulnerability reporting (the repository's Security tab → Report a vulnerability), and we will
answer there.
