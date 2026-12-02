# TARANG against published devices, on any material

`compare.py` solves the cross-section of each device in `papers.csv` with TARANG's local mode
solver and computes the number the paper states: the dispersion D₂ of the ring's resonances,
n_g, n_eff and A_eff, the nonlinear coefficient γ, the sign of D over a range of widths, or
the frequencies of a ring's dispersive waves. Only the paper's geometry, materials, cladding,
mode, pump wavelength and FSR go in; nothing is fitted.

```
python -u validation/literature/compare.py --steps 70 --dw-points 60   # every row, paper settings (free)
python -u validation/literature/compare.py --steps 70 --dw-points 60 --workers 3   # three processes at once
python -u validation/literature/compare.py --only zhang2026_d2,chang2020_d2
python validation/literature/compare.py --table            # table and figure from saved results
```

At paper settings every row together takes about a day on a laptop with one process: each
solve uses one processor core. `--workers N` runs a row's options (or, for a row with one
option, the solves of its band) in N processes at once, with the same results; each needs
about 4 GB at 70 steps, so 2-3 on a 16 GB laptop. A worker killed for lack of memory makes
that row run again with one process. Each row, option and solve prints a time-stamped line
as it starts and ends, with an estimate of the time left; each saved row records what
produced it (`run`: TARANG version and commit, Tidy3D, Python, machine, mesh, times).

Crystal rows give the cut (`crystal_cut`: `z` for the optic axis vertical, `x` or `y`) and,
for an x- or y-cut, the axis the light travels along (`propagation`, an option when the
paper does not state it); the solver then uses the crystal's ordinary and extraordinary
indices for that orientation (see the user guide, "Crystals").

Results go to `validation/literature/results/` (not committed): `literature_comparison.json`
and `.csv`, `literature_table.md` (the table below) and `literature_parity.png`.

Without `--steps`, each row uses its own `steps` from `papers.csv` (40 or 50 for the slow
bent rows, so a quick check fits in about 7 GB); `--steps 70` sets every row to the paper's
mesh. A bent row peaks at about 3.5 GB at 70 steps per wavelength, whatever the number of
wavelengths (they are solved six at a time). The dispersive-wave rows save the n_eff curve
and the core power share of the mode at each wavelength, so a mode jump can be seen.

## How a row is compared

- **Only clear numbers.** A number is compared only when the paper states it plainly, in the
  text or a table, and nowhere contradicts it. A paper that gives two values for the same
  input is used only if a number it states consistently decides between them (Black 2021:
  the 1 THz FSR decides the radius).
- **What the paper does not state** (`options`): every possibility is computed and shown
  (for example both polarisations, or both top claddings). Such a row, or one that rests on
  an assumption (`not_stated`), is at best **consistent with the stated values**, never
  "agrees".
- **Measured and simulated references** are kept apart (`reference_kind`).
- **Uncertainty.** D₂ carries TARANG's band from the film ±10 nm and the core index ±0.01
  (`band`: the slow bent-ring rows use the film only, or none). The band is shown; nothing
  is tuned.
- **Hybrid pump modes.** Where the pump mode is a TM00–TE10 mixture (its TE fraction
  comes within 0.4–0.6 somewhere in the band, in the nominal solve or one of the band's),
  the result says "pump mode hybrid". That row sits near an anticrossing, where the
  dispersion changes quickly with the geometry. TARANG follows the upper branch across the
  band and does not jump between branches.
- **Rules, fixed before running:**

  | Quantity | Agrees when |
  |---|---|
  | D₂/2π | same sign, and within 20 % or inside TARANG's band |
  | FSR (where the paper gives the radius) | within 5 %: c / (2π R n_g) |
  | n_g, n_eff, A_eff | within 10 % (A_eff: the transverse-field area, the usual waveguide definition) |
  | γ | inside the paper's error bar, in the n₂'s area convention |
  | sign of D over widths | D > 0 at five widths across the range |
  | dispersive waves | within 5 %, with the FSR within 5 % |
  | GVD β₂ of a straight waveguide | within 20 % or the paper's stated scatter, whichever is larger, or inside TARANG's band |

## Results (TARANG v0.3.0)

Every row was computed with the v0.3.0 code (main at `b7f2bf7`, before the version number was raised; the release adds only the version number, progress reporting (here and in the broadband solver), saved provenance and table wording, none of which changes a result) at paper settings: 70 steps per wavelength for every
row, and 60 wavelengths for the dispersive-wave rows, with the grid snapped two-sided. Tidy3D
was 2.12.0 (local mode solver), on a laptop (Intel Core 5 120U, 16 GB). The run took about a
day: two runs side by side, on 1-2 December 2026. The results, the table, the parity figure
and a provenance note (what ran, where, when, and how long each row took) are kept in
[`v0.3.0/`](v0.3.0/).

**13 of 19 rows agree or are consistent with the values the papers state.**

| Group | Rows | Agree or consistent |
|---|---|---|
| Isotropic platforms (Si₃N₄, GaP, AlGaAs, Ta₂O₅) | 14 | 11 |
| Uniaxial crystals (AlN, x-cut LiNbO₃) | 5 | 2 |

![TARANG against the papers](v0.3.0/literature_parity.png)

| Platform | Paper | Device / quantity | Paper's value | TARANG | Not stated in the paper | Outcome |
| --- | --- | --- | --- | --- | --- | --- |
| Si3N4 | Liu et al., Optica 5, 1347 (2018), device A | 1.58 x 0.75 um, photonic Damascene, no top cladding, TE00 at 1558 nm | 1.1 MHz (measured) | 1.29 MHz (+17 %; band 1.23-1.35) | - | **agrees** |
| Si3N4 | Liu et al., Optica 5, 1347 (2018), device A | 1.58 x 0.75 um, photonic Damascene, no top cladding, TM00 at 1558 nm | 0.967 MHz (measured) | 1.68 MHz (+74 %; band 1.51-1.85) | - | **disagrees** |
| Si3N4 | Liu et al., Optica 5, 1347 (2018), device B | 1.58 x 0.81 um, photonic Damascene, thick SiO2 top cladding, TE00 at 1596.1 nm | 1.23 MHz (measured) | 1.28 MHz (+4 %; band 1.19-1.36) | - | **agrees** |
| Si3N4 | Liu et al., Nat. Commun. 12, 2236 (2021) | 2.2 x 0.95 um, SiO2 clad, TE00, FSR 40.6 GHz | 0.224 MHz (measured) | 0.226 MHz (+1 %; band 0.22-0.232) | the wavelength of the dispersion measurement (1550 nm used) | **consistent with the stated values** |
| Si3N4 | Karpov et al., Nat. Commun. 9, 1146 (2018) | 1.45 x 0.74 um ring, TE00 at 1060 nm, their simulated D2 | -32 MHz; FSR 1001 GHz (simulated) | -38 MHz (-19 %; band -39.1--37); FSR 973.6 GHz (-2.7 %) | the top cladding (SiO2 used); the exact radius (about 23 um); whether the width is at the top or bottom of their 80-degree walls (vertical walls used) | **consistent with the stated values** |
| Si3N4 | Karpov et al., Nat. Commun. 9, 1146 (2018) | 1.45 x 0.74 um ring, TM00 at 1060 nm, their simulated D2 | 11 MHz; FSR 992 GHz (simulated) | 10 MHz (-9 %; band 9.24-10.6); FSR 962.9 GHz (-2.9 %) | the top cladding (SiO2 used); the exact radius (about 23 um); whether the width is at the top or bottom of their 80-degree walls (vertical walls used) | **consistent with the stated values** |
| Si3N4 | Moille et al., arXiv:2404.01577 (2024) | H = 430 nm, air top, TM00 at 780 nm: anomalous for W 0.575-0.775 um (their Fig. 4b) | anomalous across the widths (simulated) | D = 147-167 ps/(nm·km) | - | **agrees** |
| GaP | Wilson et al., Nat. Photonics 14, 57 (2020) | 300 x 500 nm GaP on 2 um thermal oxide, TE00 at 1550 nm: n_g 3.8, n_0 2.2, A_eff about 0.2 um^2, anomalous | n_g 3.8; n_eff 2.2; A_eff 0.2 µm²; D + (n_g measured (FSR); n_eff and A_eff simulated) | n_g 3.876 (+2.0 %); n_eff 2.141 (-2.7 %); A_eff 0.195 µm² (-2.6 %); D +2179 ps/(nm·km) | whether the 300 x 500 nm guide is air-clad (air used: not listed among the SiO2-cladded samples); the 5 nm Al2O3 layer is left out | **consistent with the stated values** |
| GaP | Wilson et al., Nat. Photonics 14, 57 (2020) | gamma = 2.4(6) x 10^2 /(W m), 50 um ring, 2 um thermal oxide | 240 ± 60 /(W·m) (measured (pump-probe)) | 229 /(W·m) (transverse area); vectorial 395 | the width of that ring (the paper's 300 x 500 nm design waveguide used); its top cladding (air used) | **consistent with the stated values** |
| AlGaAs | Chang et al., Nat. Commun. 11, 1331 (2020) | 400 x 700 nm Al0.2Ga0.8As, 3 um SiO2 below, 1.5 um SiO2 on top, fundamental TE: A_eff about 0.28 um^2 — **aeff_def transverse** | A_eff 0.28 µm² (simulated) | A_eff 0.216 µm² (-22.9 %) | the definition of their A_eff (the transverse-field and the all-field areas both computed) | **consistent with the stated values (aeff_def all_field)** |
| AlGaAs | Chang et al., Nat. Commun. 11, 1331 (2020) | 400 x 700 nm Al0.2Ga0.8As, 3 um SiO2 below, 1.5 um SiO2 on top, fundamental TE: A_eff about 0.28 um^2 — **aeff_def all_field** | A_eff 0.28 µm² (simulated) | A_eff 0.255 µm² (-8.9 %) | the definition of their A_eff (the transverse-field and the all-field areas both computed) |  |
| AlGaAs | Chang et al., Nat. Commun. 11, 1331 (2020) | R = 100 um ring, FSR 118 GHz, D2/2pi = 10.8 MHz, 400 nm film, SiO2 clad — **mode TE00** | 10.8 MHz; FSR 118 GHz (measured) | 1.52 MHz (-86 %; band 1.52-1.52); FSR 127.1 GHz (+7.7 %) | the polarisation (both computed); the width of this ring (700 nm, the paper's only stated width, used) | **consistent with the stated values (mode TM00)** |
| AlGaAs | Chang et al., Nat. Commun. 11, 1331 (2020) | R = 100 um ring, FSR 118 GHz, D2/2pi = 10.8 MHz, 400 nm film, SiO2 clad — **mode TM00** | 10.8 MHz; FSR 118 GHz (measured) | 10.9 MHz (+1 %; band 10.9-10.9); FSR 118.4 GHz (+0.3 %) | the polarisation (both computed); the width of this ring (700 nm, the paper's only stated width, used) |  |
| Ta2O5 | Zhang et al., arXiv:2610.14878 (2026) | 1.6 x 0.85 um Ta2O5 in a trench of 5 um SiO2 (Damascene), 108.32 GHz soliton, D2/2pi about 1.17 MHz; their simulated n_g 2.182 at 1550 nm — **cladding sio2, mode TE00** | 1.17 MHz; n_g 2.182 (D2 measured; n_g simulated) | 1.32 MHz (+13 %; band 1.26-1.38); n_g 2.187 (+0.2 %) | the top cladding; the polarisation; the wavelength of the D2 measurement (1550 nm used); the ring radius | **consistent with the stated values (cladding sio2, mode TE00)** |
| Ta2O5 | Zhang et al., arXiv:2610.14878 (2026) | 1.6 x 0.85 um Ta2O5 in a trench of 5 um SiO2 (Damascene), 108.32 GHz soliton, D2/2pi about 1.17 MHz; their simulated n_g 2.182 at 1550 nm — **cladding sio2, mode TM00** | 1.17 MHz; n_g 2.182 (D2 measured; n_g simulated) | 1.92 MHz (+64 %; band 1.78-2.05); n_g 2.216 (+1.6 %) | the top cladding; the polarisation; the wavelength of the D2 measurement (1550 nm used); the ring radius |  |
| Ta2O5 | Zhang et al., arXiv:2610.14878 (2026) | 1.6 x 0.85 um Ta2O5 in a trench of 5 um SiO2 (Damascene), 108.32 GHz soliton, D2/2pi about 1.17 MHz; their simulated n_g 2.182 at 1550 nm — **cladding air, mode TE00** | 1.17 MHz; n_g 2.182 (D2 measured; n_g simulated) | 1.92 MHz (+64 %; band 1.87-1.97); n_g 2.196 (+0.7 %) | the top cladding; the polarisation; the wavelength of the D2 measurement (1550 nm used); the ring radius |  |
| Ta2O5 | Zhang et al., arXiv:2610.14878 (2026) | 1.6 x 0.85 um Ta2O5 in a trench of 5 um SiO2 (Damascene), 108.32 GHz soliton, D2/2pi about 1.17 MHz; their simulated n_g 2.182 at 1550 nm — **cladding air, mode TM00** | 1.17 MHz; n_g 2.182 (D2 measured; n_g simulated) | 4.08 MHz (+249 %; band 3.95-4.2); n_g 2.249 (+3.1 %) | the top cladding; the polarisation; the wavelength of the D2 measurement (1550 nm used); the ring radius |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 21.25, height_um 0.57** | 134.9, 270.1 THz (simulated) | 169.3, 222.8 THz; FSR 1010.1 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) | **disagrees** |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 21.25, height_um 0.62** | 134.9, 270.1 THz (simulated) | 294.8 THz (one dispersive wave); FSR 1008.9 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 22.5, height_um 0.57** | 134.9, 270.1 THz (simulated) | 160.9, 239.9 THz; FSR 954.5 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 22.5, height_um 0.62** | 134.9, 270.1 THz (simulated) | no dispersive wave in the band; FSR 953.3 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 21.25, width_um 0.737, height_um 0.415** | 208.7, 418.2 THz (simulated) | no dispersive wave in the band; FSR 981.0 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) | **disagrees** |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 21.25, width_um 0.737, height_um 0.465** | 208.7, 418.2 THz (simulated) | 209.5, 394.6 THz; FSR 979.3 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 21.25, width_um 0.775, height_um 0.415** | 208.7, 418.2 THz (simulated) | no dispersive wave in the band; FSR 984.1 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 21.25, width_um 0.775, height_um 0.465** | 208.7, 418.2 THz (simulated) | 202, 375.6 THz; FSR 982.6 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 22.5, width_um 0.737, height_um 0.415** | 208.7, 418.2 THz (simulated) | no dispersive wave in the band; FSR 926.5 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 22.5, width_um 0.737, height_um 0.465** | 208.7, 418.2 THz (simulated) | 209.3, 396.3 THz; FSR 924.9 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 22.5, width_um 0.775, height_um 0.415** | 208.7, 418.2 THz (simulated) | no dispersive wave in the band; FSR 929.5 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 415 x 737 (text) or 775 (caption) nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1064 nm: dispersive waves 208.7 and 418.2 THz — **bend_radius_um 22.5, width_um 0.775, height_um 0.465** | 208.7, 418.2 THz (simulated) | 201.7, 377.6 THz; FSR 928.1 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the width (737 nm in the text, 775 nm in the caption: both computed); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| AlN | Liu et al., Nat. Commun. 12, 5428 (2021), 50 um ring | 1.0 x 2.3 um AlN ring, radius 50 um, TM00, epitaxial on c-plane sapphire, SiO2 protection layer on top; D2/2pi ~6.12 MHz measured (MZI-calibrated); repetition rate ~433 GHz — **pump_nm 1530** | 6.12 MHz; FSR 433 GHz (measured) | 22.9 MHz (+274 %; band 22.6-23.2); FSR 417.8 GHz (-3.5 %) | the pump wavelength ('around the telecom band': 1530, 1550 and 1565 nm computed); the SiO2 top thickness (2 um used); the sidewall angle (the paper mentions slanted walls; vertical walls drawn); the AlN index data (the paper cites its ref. 42; bulk crystal, Pastrnak 1966, used) | **disagrees** |
| AlN | Liu et al., Nat. Commun. 12, 5428 (2021), 50 um ring | 1.0 x 2.3 um AlN ring, radius 50 um, TM00, epitaxial on c-plane sapphire, SiO2 protection layer on top; D2/2pi ~6.12 MHz measured (MZI-calibrated); repetition rate ~433 GHz — **pump_nm 1550** | 6.12 MHz; FSR 433 GHz (measured) | 23.7 MHz (+288 %; band 23.4-24); FSR 417.6 GHz (-3.5 %) | the pump wavelength ('around the telecom band': 1530, 1550 and 1565 nm computed); the SiO2 top thickness (2 um used); the sidewall angle (the paper mentions slanted walls; vertical walls drawn); the AlN index data (the paper cites its ref. 42; bulk crystal, Pastrnak 1966, used) |  |
| AlN | Liu et al., Nat. Commun. 12, 5428 (2021), 50 um ring | 1.0 x 2.3 um AlN ring, radius 50 um, TM00, epitaxial on c-plane sapphire, SiO2 protection layer on top; D2/2pi ~6.12 MHz measured (MZI-calibrated); repetition rate ~433 GHz — **pump_nm 1565** | 6.12 MHz; FSR 433 GHz (measured) | 24.3 MHz (+297 %; band 23.9-24.7); FSR 417.5 GHz (-3.6 %) | the pump wavelength ('around the telecom band': 1530, 1550 and 1565 nm computed); the SiO2 top thickness (2 um used); the sidewall angle (the paper mentions slanted walls; vertical walls drawn); the AlN index data (the paper cites its ref. 42; bulk crystal, Pastrnak 1966, used) |  |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TE00, top width 0.8 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation y** | 330 ± 32 fs²/mm (measured (fitted curve)) | 233 fs²/mm (-30 %; band 211-255) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) | **disagrees** |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TE00, top width 0.8 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation z** | 330 ± 32 fs²/mm (measured (fitted curve)) | 190 fs²/mm (-42 %; band 169-212) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) |  |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TE00, top width 1.85 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation y** | 84 ± 32 fs²/mm (measured (fitted curve)) | 135 fs²/mm (+60 %; band 123-148) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) | **consistent with the stated values (propagation z)** |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TE00, top width 1.85 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation z** | 84 ± 32 fs²/mm (measured (fitted curve)) | 100 fs²/mm (+19 %; band 88-112) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) |  |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TM00, top width 0.8 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation y** | 427 ± 35 fs²/mm (measured (fitted curve)) | 364 fs²/mm (-15 %; band 310-421) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) | **consistent with the stated values (propagation y; propagation z)** |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TM00, top width 0.8 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation z** | 427 ± 35 fs²/mm (measured (fitted curve)) | 453 fs²/mm (+6 %; band 397-512) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) |  |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TM00, top width 1.85 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation y** | 125 ± 35 fs²/mm (measured (fitted curve)) | 168 fs²/mm (+34 %; band 129-210) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) | **disagrees** |
| LiNbO3 | Fergestad et al., arXiv:2312.17108 (2023), TM00, top width 1.85 um | x-cut LNOI: 600 nm LN etched 430 nm (a 170 nm slab), 60 deg sidewalls (AFM/SEM), ~10 um SU-8 on top, 2 um thermal oxide; GVD at 1550 nm from the fit across top widths 0.8-1.85 um (standard deviation about the fit 32 fs2/mm TE, 35 fs2/mm TM; single measured points from 323 (TE) and 517 (TM) down to 15 and 39 fs2/mm); the paper's own simulation (Lumerical, 1350-1750 nm): TE00 115-460 and TM00 70-970 fs2/mm at 0.8 um, TE00 120-200 and TM00 12-520 fs2/mm at 1.85 um; agreement stated as good on a general scale — **propagation z** | 125 ± 35 fs²/mm (measured (fitted curve)) | 164 fs²/mm (+31 %; band 130-197); pump mode hybrid (TE/TM mixture up to 0.49) | the direction of propagation in the x-cut (crystal y and z both computed); the SU-8 index (Microchem SU-8 3000 datasheet used); the LN index data (congruent LiNbO3, Zelmon 1997, used) |  |

### Notes on the rows that disagree

- **Liu et al. 2018, device A, TM00 (+74 %).** The same ring's TE00 agrees (+17 %), and the
  two modes' FSRs give the same radius (252.1 and 252.0 µm), so n_g is right for both. An
  independent finite-element solve (femwell) of the same cross-section gives the same n_g
  to 0.05 % and the same D₂ to within 6 %. Of the shape details the paper does not state,
  only the core height moves TM00 enough: at 0.70 µm instead of the nominal 0.75 µm (as the
  final polishing of the Damascene process can leave), TE00 is −7 % and TM00 −14 %. Wall
  angles of 95–100°, 20–50 nm of oxide left on top, or a core index 0.02 lower do not
  explain it. The row is kept as computed from the stated numbers.
- **Black et al. 2021, 1550 nm.** The dispersive waves are very sensitive to the film.
  - **570 nm as the total thickness (pedestal included):** TARANG puts them at 169.3 and
    222.8 THz (R = 21.25 µm, FSR 1010 GHz), or at 160.9 and 239.9 THz (R = 22.5 µm).
  - **570 nm above the 50 nm pedestal:** there is one wave at 294.8 THz (R = 21.25 µm), or
    none in the solved band (R = 22.5 µm).

  The paper's 134.9 and 270.1 THz lie between the two readings. A 50 nm change of film moves
  these waves by 50–70 THz, so this row tests how well the film is known more than it tests
  the solver.
- **Black et al. 2021, 1064 nm.** Here the film reading decides whether there are dispersive
  waves at all.
  - **415 nm as the total thickness (pedestal included):** the pump sits in normal
    dispersion (D₂/2π −18 to −22 MHz), so there is no dispersive wave in any of the four
    radius and width options.
  - **415 nm above the 50 nm pedestal:** anomalous dispersion (D₂/2π +40 to +50 MHz) and two
    waves. With the text's width (737 nm) they are at 209.5 and 394.6 THz (R = 21.25 µm, FSR
    979 GHz) or 209.3 and 396.3 THz (R = 22.5 µm): the first within 0.4 % of the paper's 208.7
    THz, the second 5.6 % below its 418.2 THz. With the caption's width (775 nm) they are at
    about 202 and 376 THz.

  So with the film above the pedestal, the first wave lands on the paper's value and the
  second about 23 THz low. As at 1550 nm, the row is kept as computed and counted as
  disagreeing.
- **Chang et al. 2020, TE00 option (−86 %, FSR +7.7 %)** is the polarisation the
  measurement was not made on: the TM00 option agrees to 1 % in D₂ and 0.3 % in FSR.
- **Liu et al. 2021, AlN ring (D₂ about 3.9 times the paper's, at every pump wavelength).**
  The FSR is only 3.5 % low, so the guide's size and index are close. The definition of D₂ is
  the paper's (D_int = D₂μ²/2 + …, D₁/2π the FSR). Slanted walls of 70–90°, with the width
  taken at the top or at the bottom, do not bring D₂ near the paper's value either. What
  remains is what the paper does not state: chiefly the index of its epitaxial film (bulk
  crystal data used here) and the cladding. Kept as computed.
- **Fergestad et al. 2023, x-cut LiNbO₃.** The paper's values are a two-exponential curve
  fitted through measured points that scatter from 323 down to 15 fs²/mm (TE). The paper's
  own simulation agrees with that curve "on a general scale" only: at 1.85 µm its TE00 lies
  at 120–200 fs²/mm, above the fitted 84. TARANG agrees for TM00 at 0.8 µm (both directions)
  and TE00 at 1.85 µm (light along crystal z), and not for TE00 at 0.8 µm (−30 % and −42 %).
  The TM00 row at 1.85 µm with light along z is flagged **pump mode hybrid**: that geometry
  sits on the TM00–TE10 anticrossing, where the dispersion changes quickly with the shape,
  so its +31 % says little either way.

Known differences, for every row: the papers' films (index, thickness), sidewall angles
(TARANG draws vertical walls except where a paper states them) and claddings where a paper
does not state them.
