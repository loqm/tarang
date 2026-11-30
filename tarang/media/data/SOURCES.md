# Material data: sources and coverage

Every material TARANG can fit comes from a CSV in this folder, registered under a
key in [`../media.json`](../media.json). Columns are `wl` (wavelength in µm, strictly
increasing), `n` and, where measured, `k`. `get_medium(key, wl_range=...)` fits a
pole-residue model to the rows inside `wl_range`.

**Check the range before you simulate.** Outside the tabulated range the fitted
index is an extrapolation. TARANG warns when `wl_range` extends beyond the data and
refuses a range with no data at all.

## Summary

| Key | File | Material | Range (µm) | n at 1.55 µm | Columns |
|---|---|---|---|---|---|
| `si3n4` | `Luke_Si3N4.csv` | Stoichiometric Si₃N₄ film | 0.310 – 5.504 | 1.9963 | wl, n |
| `si3n4_hong` | `Hong_Si3N4_LPCVD.csv` | LPCVD SiN | 0.423 – 1.633 | 1.9897 | wl, n |
| `sio2` | `Malitson_fusedSilica.csv` | Fused silica (bulk) | 0.400 – 3.000 | 1.4440 | wl, n |
| `sio2_nyakuchena` | `Nyakuchena_fusedSilica.csv` | Silica glass microspheres | 1.100 – 1.650 | 1.4204 | wl, n |
| `si` | `Wang_Si_25C.csv` | Crystalline Si (thin SOI film), 25 °C | 0.400 – 1.305 | not covered | wl, n, k |
| `si_franta` | `_Franta_Si_300K.csv` | Float-zone crystalline Si, 300 K | 0.031 – 309.96 | 3.4795 | wl, n, k |
| `ta2o5` | `Black_Ta2O5_Sellmeier.csv` | Ion-beam-sputtered tantala (Ta₂O₅) film | 0.500 – 5.000 | 2.0591 | wl, n |
| `gap` | `Wei_GaP_295K.csv` | Crystalline GaP, 295 K | 0.700 – 12.500 | 3.0551 | wl, n |
| `al0.2ga0.8as` | `Gehrsitz_Al0.20Ga0.80As_296K.csv` | Al₀.₂Ga₀.₈As, 296 K, below the direct gap | 0.800 – 3.000 | 3.2654 | wl, n |
| `si3n4_pecvd` | `Beliaev_SiN_PECVD.csv` | Si₃N₄ by PECVD (one recipe) | 0.300 – 1.688 | 1.9904 | wl, n, k |
| `tio2_ald` | `Siefke_TiO2_ALD.csv` | Amorphous TiO₂ film, ALD | 0.300 – 5.989 | 2.2808 | wl, n, k |
| `al2o3_ald` | `RodriguezdeMarcos_Al2O3_PEALD.csv` | Amorphous Al₂O₃ film, PEALD | 0.302 – 5.984 | 1.6460 | wl, n, k |
| `hfo2` | `Franta_HfO2_film.csv` | Amorphous HfO₂ film, e-beam evaporated | 0.300 – 5.989 | 2.0520 | wl, n, k |
| `as2s3` | `Rodney_As2S3_glass.csv` | As₂S₃ glass, 25 °C | 0.570 – 6.000 | 2.4373 | wl, n |
| `ingap` | `Ferrini_Ga0.51In0.49P.csv` | Ga₀.₅₁In₀.₄₉P on GaAs (MOVPE) | 0.700 – 6.000 | 3.1052 | wl, n |
| `su8` | `Microchem_SU-8_3000.csv` | SU-8 3000 epoxy photoresist | 0.330 – 1.700 | 1.5552 | wl, n |
| `linbo3` | `Zelmon_LiNbO3_o.csv`, `Zelmon_LiNbO3_e.csv` | LiNbO₃, congruent, 21 °C (o, e) | 0.400 – 5.000 | 2.2111 (o), 2.1376 (e) | wl, n |
| `aln` | `Pastrnak_AlN_o.csv`, `Pastrnak_AlN_e.csv` | AlN single crystal (o, e) | 0.300 – 5.000 | 2.1199 (o), 2.1602 (e) | wl, n |
| `sic_4h` | `Wang_4H-SiC_o.csv`, `Wang_4H-SiC_e.csv` | 4H-SiC (o, e) | 0.410 – 5.000 (e: to 2.320) | 2.5644 (o), 2.6087 (e) | wl, n |
| `sapphire` | `Malitson_sapphire_o.csv`, `Malitson_sapphire_e.csv` | Synthetic sapphire, 20 °C (o, e) | 0.300 – 5.000 | 1.7462 (o), 1.7384 (e) | wl, n |
| `air` | none | Vacuum / air | any | 1 | handled in code |

n at 1.55 µm is interpolated from the tabulated data, not from a fit.

### Which one to use at 1550 nm

* **Silicon nitride:** `si3n4` (Luke) covers the whole telecom and mid-IR range.
  `si3n4_hong` ends at 1.633 µm, so it cannot describe a comb spanning well beyond
  the C/L bands.
* **Oxide:** `sio2` (Malitson, bulk fused silica, n = 1.444) is the standard choice
  for thermal or deposited oxide claddings and the buried oxide. `sio2_nyakuchena`
  is about 0.024 lower at 1550 nm. It was measured on glass microspheres, not on
  bulk fused silica or a thermal oxide film. Before v0.1.0 it was what `sio2`
  pointed to.
* **Silicon** (e.g. the handle wafer under a grating coupler): use **`si_franta`**.
  `si` (Wang) ends at 1.305 µm, so `get_medium("si", wl_range=(1.45, 1.65))` raises
  an error, and a wider range that only overlaps the data extrapolates. `si_franta`
  fits to within 1e-6 in index over 1.45–1.65 µm.

## References

Each dataset was taken from [refractiveindex.info](https://refractiveindex.info). The
details below are as listed there for each dataset.

**`si3n4`: Luke_Si3N4.csv**
K. Luke, Y. Okawachi, M. R. E. Lamont, A. L. Gaeta, M. Lipson, "Broadband
mid-infrared frequency comb generation in a Si₃N₄ microresonator,"
*Opt. Lett.* **40**, 4823–4826 (2015).
[doi:10.1364/OL.40.004823](https://doi.org/10.1364/OL.40.004823).
Sample: 340 nm stoichiometric Si₃N₄ on 3.1 µm thermal SiO₂ on Si. 101 points.

**`si3n4_hong`: Hong_Si3N4_LPCVD.csv**
Y. Hong, Y. Hong, J. Hong, G.-W. Lu, "Dispersion optimization of silicon nitride
waveguides for efficient four-wave mixing," *Photonics* **8**, 161 (2021).
[doi:10.3390/photonics8050161](https://doi.org/10.3390/photonics8050161).
LPCVD SiN. 35 points about 0.035 µm apart at non-round wavelengths, consistent with
values read from the paper's dispersion figure.

**`sio2`: Malitson_fusedSilica.csv**
I. H. Malitson, "Interspecimen comparison of the refractive index of fused silica,"
*J. Opt. Soc. Am.* **55**, 1205–1208 (1965).
[doi:10.1364/JOSA.55.001205](https://doi.org/10.1364/JOSA.55.001205).
Bulk fused silica, 20 °C. The file tabulates Malitson's Sellmeier formula from 0.4 to
3.0 µm in 0.01 µm steps (261 points; agrees with the formula to 1e-10).

**`sio2_nyakuchena`: Nyakuchena_fusedSilica.csv**
M. Nyakuchena, C. Juntunen, P. Shea, Y. Sung, "Refractive index dispersion
measurement in the short-wave infrared range using synthetic phase microscopy,"
*Phys. Chem. Chem. Phys.* **25**, 23141–23149 (2023).
[doi:10.1039/D3CP03158F](https://doi.org/10.1039/D3CP03158F).
Silica glass microspheres, 23 °C. 101 points.

**`si`: Wang_Si_25C.csv**
X. Wang, C. Shi, Q. Zheng, D. Thompson, "Resonant enhancement of the
thermoreflectance response of silicon nanodisks," *Appl. Phys. Lett.* **127**,
061103 (2025). [doi:10.1063/5.0276240](https://doi.org/10.1063/5.0276240).
Crystalline Si film (silicon-on-insulator, about 224 nm) on SiO₂, ellipsometry, 25 °C.
216 points with n and k.

**`si_franta`: _Franta_Si_300K.csv**
D. Franta, A. Dubroka, C. Wang, A. Giglia, J. Vohánka, P. Franta, I. Ohlídal,
"Temperature-dependent dispersion model of float zone crystalline silicon,"
*Appl. Surf. Sci.* **421**, 405–419 (2017).
[doi:10.1016/j.apsusc.2017.02.021](https://doi.org/10.1016/j.apsusc.2017.02.021).
Float-zone c-Si at 300 K, combined ellipsometry and spectrophotometry. 4001 points
with n and k.

**`ta2o5`: Black_Ta2O5_Sellmeier.csv**
J. A. Black, R. Streater, K. F. Lamee, D. R. Carlson, S.-P. Yu, S. B. Papp,
"Group-velocity-dispersion engineering of tantala integrated photonics,"
*Opt. Lett.* **46**, 817–820 (2021). Their Eq. 1 (`tarang.media.index_models.n_ta2o5_black`), a third-order Sellmeier fit to
ellipsometry of ion-beam-sputtered tantala, stated valid from 0.5 to 5 µm (rms error
0.00057):

n² = 1 + 0.033 λ²/(λ² − 0.368²) + 3.212 λ²/(λ² − 0.1639²) + 3.747 λ²/(λ² − 14.5²), λ in µm.

The file tabulates it from 0.50 to 5.00 µm in 0.01 µm steps (451 points). The poles are
read as squares of 0.368, 0.1639 and 14.5 µm; this gives n = 2.059 at 1550 nm, as the
paper's films. The same fit is what Black et al. used for their simulated GVD, so the
dispersion check against their rings compares like with like. Their measured table (Data
File 1, 200 nm – 10 µm) can replace this file if a wider range is needed. Kerr index,
thermo-optic coefficient and transparency window: see `materials.json`.

**`gap`: Wei_GaP_295K.csv**
J. Wei, J. M. Murray, J. O. Barnes, D. M. Krein, P. G. Schunemann, S. Guha,
"Temperature dependent Sellmeier equation for the refractive index of GaP,"
*Opt. Mater. Express* **8**, 485–490 (2018).
[doi:10.1364/OME.8.000485](https://doi.org/10.1364/OME.8.000485).
Their Eq. 3 with Table 2, valid from 0.7 to 12.5 µm and 78 to 450 K:
n² = A(T) + B(T)/(λ² − C) + D(T)/(λ² − E), λ in µm, T in K. Tabulated at 295 K (their room
temperature) from 0.70 to 12.50 µm in 0.01 µm steps (1181 points). n = 3.0551 at 1550 nm.
The formula is `tarang.media.index_models.n_gap_wei`.

**`al0.2ga0.8as`: Gehrsitz_Al0.20Ga0.80As_296K.csv**
S. Gehrsitz, F. K. Reinhart, C. Gourgon, N. Herres, A. Vonlanthen, H. Sigg, "The
refractive index of AlxGa1−xAs below the band gap: Accurate determination and empirical
modeling," *J. Appl. Phys.* **87**, 7825–7837 (2000).
[doi:10.1063/1.373462](https://doi.org/10.1063/1.373462).
Their Eqs. 11–14 with Table IV (composition polynomials) and Table II (GaAs Fit 2
temperature terms, GaAs- and AlAs-like phonon terms), evaluated for x = 0.20 at
23 °C (296.15 K), from 0.80 to 3.00 µm in 0.005 µm steps (441 points). The model holds
below the direct gap (1.707 eV, 0.726 µm, for x = 0.2) up to 3 µm; their stated fit
quality is σ ≈ 0.001–0.003 in n. For x = 0 it gives n = 3.3743 for GaAs at 1550 nm.
n = 3.2654 at 1550 nm. The formula is `tarang.media.index_models.n_algaas_gehrsitz`; a
table for another composition is one call to it. (Pu et al., Optica 3, 823 (2016), used
Afromowitz's model, Solid State Commun. 15, 59 (1974); Gehrsitz et al. is the later and
more precise one.)

## Adding a material

1. Put the CSV in this folder with a header line `wl,n` or `wl,n,k` (wavelength in
   µm, strictly increasing). A stacked refractiveindex.info export (an `n` block
   followed by a `wl,k` block) also works; it is merged in memory and the file is
   never modified.
2. Add a lower-case key to `tarang/media/media.json`, with the path relative to `tarang/media/`
   (`"data/<file>.csv"`).
3. Add an entry under the same key to `tarang/media/materials.json`: Kerr index `n2_m2_w`,
   `dn_dT_per_K`, `band_gap_ev` and `transparent_um` ([lo, hi] in µm), each with its
   `*_source`. Leave a value `null` when no published value is at hand: a design then asks
   for yours instead of using another material's.
4. Add a row to the summary table and a reference here.
5. Run `python -m pytest tests/test_packaging.py tests/test_docs.py tests/test_v020_materials.py`.
   These tests fail if a registered file is missing, is not shipped with the package, is
   not listed in this file or has no entry in `materials.json`.

Changing an existing file's bytes (even its line endings) invalidates the fitted
material cache for that key, and with it the cache key of every simulation that uses
it. Two files (`Luke_Si3N4.csv`, `Nyakuchena_fusedSilica.csv`) are stored with
Windows line endings for that reason; `.gitattributes` leaves CSVs untouched.

## Added in v0.3.0

Each file below was made from the refractiveindex.info database (references as listed
there; check them against the papers before citing)
([github.com/polyanskiy/refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database)):
tabulated data kept as given between 0.3 and 6 µm, formulas evaluated every 0.01 µm over
their stated range (to 6 µm). A deposited film's index depends on its recipe: use your own
film's measured index (a CSV of your own) when you have it. None of these has a Kerr index
in the registry yet; give yours in `[assumptions] n2_m2_w` (and its area convention in
`[assumptions] n2_convention`).

**`si3n4_pecvd`: Beliaev_SiN_PECVD.csv**
L. Yu. Beliaev, E. Shkondin, A. V. Lavrinenko, O. Takayama, "Optical, structural and
composition properties of silicon nitride films deposited by reactive radio-frequency
sputtering, low pressure and plasma-enhanced chemical vapor deposition," *Thin Solid Films*
**763**, 139568 (2022). One PECVD recipe, 100 nm film; tabulated n, k from 0.211 to
1.688 µm (kept from 0.3 µm). Ends at 1.69 µm: not for combs spanning far beyond the L band.

**`tio2_ald`: Siefke_TiO2_ALD.csv**
T. Siefke et al., "Materials pushing the application limits of wire grid polarizers further
into the deep ultraviolet spectral range," *Adv. Opt. Mater.* **4**, 1780–1786 (2016).
350 nm TiO₂ by atomic layer deposition; ellipsometry and spectrophotometry.

**`al2o3_ald`: RodriguezdeMarcos_Al2O3_PEALD.csv**
L. V. Rodriguez de Marcos et al., "Self-consistent optical properties of PEALD-Al₂O₃ thin
films," as listed in the database: *Opt. Express* **7**, 1750–1764 (2016). Plasma-enhanced
ALD at 300 °C.

**`hfo2`: Franta_HfO2_film.csv**
D. Franta, D. Nečas, I. Ohlídal, "Universal dispersion model for characterization of
optical thin films over wide spectral range: application to hafnia," *Appl. Opt.* **54**,
9108–9119 (2015). 112.7 nm amorphous film, e-beam evaporated.

**`as2s3`: Rodney_As2S3_glass.csv**
W. S. Rodney, I. H. Malitson, T. A. King, "Refractive index of arsenic trisulfide,"
*J. Opt. Soc. Am.* **48**, 633–635 (1958). Bulk glass, 25 °C; Sellmeier formula from 0.57
to 11.8 µm, tabulated here to 6 µm.

**`ingap`: Ferrini_Ga0.51In0.49P.csv**
R. Ferrini, G. Guizzetti, M. Patrini, A. Parisini, L. Tarricone, B. Valenti, "Optical
functions of InGaP/GaAs epitaxial layers from 0.01 to 5.5 eV," as listed in the database:
*Eur. Phys. J. B* **84**, 449–458 (2002). Ga₀.₅₁In₀.₄₉P lattice-matched to GaAs by MOVPE;
formula from 0.689 µm, tabulated here from 0.70 µm.

## Added in v0.3.0: crystals and SU-8

Made the same way, from the refractiveindex.info database: Sellmeier and Cauchy formulas
evaluated every 0.01 µm over their stated range. A uniaxial crystal has two tables, its
ordinary (o, field perpendicular to the optic axis) and extraordinary (e, field along it)
index; `media.json` lists both, and TARANG builds an anisotropic medium from them for the
crystal's orientation (`tarang/media/crystal.py`). None has a Kerr index in the registry
yet: give yours in `[assumptions] n2_m2_w`, for the polarisation your device uses.

**`linbo3`: Zelmon_LiNbO3_o.csv, Zelmon_LiNbO3_e.csv**
D. E. Zelmon, D. L. Small, D. Jundt, "Infrared corrected Sellmeier coefficients for
congruently grown lithium niobate and 5 mol.% magnesium oxide-doped lithium niobate,"
*J. Opt. Soc. Am. B* **14**, 3319–3322 (1997). Congruent LiNbO₃, 21 °C; 0.4–5.0 µm.
(MgO-doped LiNbO₃ is not included.)

**`aln`: Pastrnak_AlN_o.csv, Pastrnak_AlN_e.csv**
J. Pastrňák, L. Roskovcová, "Refraction index measurements on AlN single crystals," *Phys.
Stat. Sol.* **14**, K5–K8 (1966). Bulk single crystal; a sputtered or epitaxial film can
differ: use your film's measured index when you have it.

**`sic_4h`: Wang_4H-SiC_o.csv, Wang_4H-SiC_e.csv**
S. Wang, M. Zhan, G. Wang, H. Xuan, W. Zhang, C. Liu, C. Xu, Y. Liu, Z. Wei, X. Chen,
"4H-SiC: a new nonlinear material for midinfrared lasers," *Laser Photonics Rev.* **7**,
831–838 (2013). The extraordinary formula is stated to 2.325 µm (tabulated here to 2.32).

**`sapphire`: Malitson_sapphire_o.csv, Malitson_sapphire_e.csv**
I. H. Malitson, M. J. Dodge, "Refractive index and birefringence of synthetic sapphire,"
*J. Opt. Soc. Am.* **62**, 1405 (1972). 20 °C.

**`su8`: Microchem_SU-8_3000.csv**
Microchem SU-8 3000 data sheet (2011), Cauchy formula, 0.32–1.7 µm (tabulated from 0.33).
The index of a processed SU-8 layer depends on its bake and exposure.

Not added, and why: diamond (no broadband index table in the database that a pole-residue
fit can use; only 19 points across 0.31–3.1 µm), Hydex and germanium–antimony–selenide
glasses (no published dispersion data found there), and GaN (the database's extraordinary
index of wurtzite GaN, Barker and Ilegems 1973, has only an infrared phonon term and no
electronic dispersion, so it gives almost no dispersion in the near infrared; its other
GaN sets give the ordinary index only).

