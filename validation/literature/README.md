# TARANG against published devices, on any material

`compare.py` solves the cross-section of each device in `papers.csv` with TARANG's local mode
solver and computes the number the paper states: the dispersion D₂ of the ring's resonances,
n_g, n_eff and A_eff, the nonlinear coefficient γ, the sign of D over a range of widths, or
the frequencies of a ring's dispersive waves. Only the paper's geometry, materials, cladding,
mode, pump wavelength and FSR go in; nothing is fitted.

```
python validation/literature/compare.py --steps 70 --dw-points 60   # every row, paper settings (6-10 h, free)
python validation/literature/compare.py --only zhang2026_d2,chang2020_d2
python validation/literature/compare.py --table            # table and figure from saved results
```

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

## Results

**Check run, not the paper's numbers.** The table below is from a check run at reduced
meshes (70 steps per wavelength for the straight rows; 50 for Chang's and Karpov's rings;
40 with 60 wavelengths for Black's; grid snapped two-sided). The paper's table is the run at
`--steps 70 --dw-points 60`, which replaces this one. Black et al.'s 1064 nm row (8 option
combinations) was too slow for the check run and is computed only in that run.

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
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 21.25, height_um 0.57** | 134.9, 270.1 THz (simulated) | 170.6, 221.4 THz; FSR 1010.2 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) | **disagrees** |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 22.5, height_um 0.57** | 134.9, 270.1 THz (simulated) | 161.7, 239.0 THz; FSR 954.5 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |
| Ta2O5 | Black et al., Opt. Lett. 46, 817 (2021) | 570 x 1560 nm, 1 THz FSR, air top, 50 nm tantala pedestal, pump 1550 nm: dispersive waves 134.9 and 270.1 THz — **bend_radius_um 21.25, height_um 0.62** | 134.9, 270.1 THz (simulated) | 294.6, 294.6 THz; FSR 1009.0 GHz | the radius (21.25 um in the text, 22.5 um in one caption: both computed, the 1 THz FSR decides); the polarisation (TE00 used); whether the film thickness includes the 50 nm pedestal (both computed: the stated thickness as the total, and the stated thickness above the pedestal); the BOX thickness (3 um used) |  |

### Notes on the rows that disagree

- **Liu et al. 2018, device A, TM00 (+74 %).** The same ring's TE00 agrees (+17 %), and the
  two modes' FSRs give the same radius (252.1 and 252.0 µm), so n_g is right for both. An
  independent finite-element solve (femwell) of the same cross-section gives the same n_g
  to 0.05 % and the same D₂ to within 6 %. Of the shape details the paper does not state,
  only the core height moves TM00 enough: at 0.70 µm instead of the nominal 0.75 µm (as the
  final polishing of the Damascene process can leave), TE00 is −7 % and TM00 −14 %. Wall
  angles of 95–100°, 20–50 nm of oxide left on top, or a core index 0.02 lower do not
  explain it. The row is kept as computed from the stated numbers.
- **Black et al. 2021, 1550 nm.** The dispersive waves are very sensitive to the film. With
  the stated 570 nm as the total thickness (pedestal included), TARANG puts them at 170.6
  and 221.4 THz (R = 21.25 µm, FSR 1010 GHz); with 570 nm above the 50 nm pedestal, one
  wave at 294.6 THz and the other below 123 THz, outside the solved band. The paper's 134.9
  and 270.1 THz lie between the two readings. A 50 nm change of film moves these waves by
  50–70 THz, so this row tests how well the film is known more than the solver.
- **Chang et al. 2020, TE00 option (−86 %, FSR +7.7 %)** is the polarisation the measurement
  was not made on: the TM00 option agrees to 1 % in D₂ and 0.3 % in FSR.

Known differences, for every row: the papers' films (index, thickness), sidewall angles
(TARANG draws vertical walls here) and claddings where a paper does not state them.
