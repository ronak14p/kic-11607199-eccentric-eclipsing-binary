# Reproduction of the KIC 11607199 eclipse measurements

Ronak Patel (Avon Labs) · December 13, 2026

Kepler vetting already documented the early secondary and both threshold-crossing event positions. This analysis makes no discovery, first measurement or first localization claim. A denotes the brighter pulsator KIC 11607193 and B the proposed foreground binary KIC 11607199.

## Published evidence and contribution

- [Coughlin et al. (2016), DR24, J/ApJS/224/12](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/224/12) give `Ph-sec-dv = 0.496` and `Ph-sec-alt = 0.497` for KOI 0983.02. [Thompson et al. (2018), DR25 Robovetter input](https://github.com/nasa/kepler-robovetter) give `mod_ph_sec_dv = 0.496145` and `mod_ph_sec_alt = 0.497109` for 011607193-01. [Morton et al. (2016), table 6](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/822/86/table6) list the signal with blank FPP fields. These row values come from independent external catalog cross-checks, outside the raw freeze.
- We visually checked the frozen [DR25 TCERT](https://archive.stsci.edu/missions/kepler/dv_files/0116/011607193/kplr011607193_q1_q17_dr25_obs_tcert.pdf). Page 2 reports `Sec Phase: 2.572 Days` at 5.17760 days (−24.19 minutes, about −24.2), with 17-quarter PRF offsets near KIC 11607199. Page 11 shows phase 0.496 and 20.3σ. Pages 22 and 34 locate the half-period TCE at the same neighbor, with 17 good PRF quarters and offsets of 5.790 ± 0.080 arcsec from KIC and 5.858 ± 0.081 arcsec from the out-of-transit centroid.
- No B entry was found in the frozen Villanova, Kirk, Abdul-Masih, Prša TESS, Gaia DR3/DR4 EB, VSX, ASAS-SN or Chen ZTF searches. Further non-matches in Conroy, Armstrong, Windemuth, Kjurkchieva, Kim, IJspeert and DR3 NSS are external catalog checks only. See [§5](paper/kic-11607199-eccentric-eclipsing-binary.pdf) for identifiers, catalog versions and search limits. These checks do not establish completeness.
- The result combines 18-quarter timing at B (apparent e cos ω ≈ −0.00486), separate 18/18 primary and 18/18 secondary difference-centroid preferences for B, Gaia DR3/DR4 support for a foreground cool dwarf system (20.84σ DR4 parallax difference), approximate dilution-corrected losses of 18.6% and 7.5%, and recurrence in nine TESS sectors over a roughly 15-year Kepler–TESS baseline.

## Offline reproduction

The analysis used CPython 3.14.8, NumPy 2.5.5 and Astropy 8.0.3. The [reproduction instructions](README.md) include environment setup and the full command sequence. Both reductions reproduced the distributed JSON byte for byte. The regenerated vector figure also matched exactly.

| Check | Exit | Observed result |
|---|---:|---|
| Raw SHA-256 | 0 | 52/52 matched |
| Fetcher offline verification | 0 | 52 files, 85 fields, 12 shortlist matches |
| Primary reduction with plot | 0 | JSON and SVG regenerated |
| Independent reduction | 0 | JSON regenerated from the raw files |
| Numerical comparison | 0 | 859 shared numbers agreed under the tolerances below |
| Freeze replay | 0 | Both intact runs returned 0 and matched the saved JSON byte for byte with Python networking blocked. Both damaged-copy runs returned 1 as required. |
| SVG rendering and visual check | 0 | Navy Kepler and violet TESS timing rows, separate teal/rust eclipse profiles, +5 tick, legible labels. |

The comparator uses relative tolerance 10⁻¹³ and absolute tolerance 10⁻⁸ for primary values above 0.01 in magnitude, 10⁻¹⁵ otherwise. The single-pixel triangular reduction is an additional independent-only diagnostic. The freeze test truncates a temporary copy of `dr3` by one byte. It requires `ValueError: dr3` and `RuntimeError: raw/dr3` respectively. The original stays intact.

## Scientific checks

| Measurement | Result |
|---|---|
| Standard Kepler B/A lag | −23.075926 min, 95% quarter bootstrap −23.516 to −22.631 |
| B aperture without division by A | −22.178148497 ± 0.393187966 min (standard error), 18/18 negative, range −24.127 to −17.727 |
| Grid check | B alone −22.173 on the original 0.25-min grid. Local 0.01-min refinement gives −22.178 for B alone and −23.049 for B/A. |
| Single B pixel divided by A, triangular template | −23.680556 min. Three-method span 1.502407 min, larger than the sampling half-width. |
| Light travel for an assumed 1 M☉ total | a/c = 0.487123 min. The [Barlow et al. (2012)](https://arxiv.org/pdf/1204.3321) circular delay is bounded by a/c for 1/3 ≤ q ≤ 3 and by 2a/c = 0.974245 min for arbitrary positive q. Neither can dominate the measured lag. |
| TESS versus Kepler | −16.256 versus −23.076 min. Welch t = 1.838, df = 8.063, two-sided p = 0.103. Consistent with zero apsidal motion. |
| TESS with five modes removed per sector | −20.784 ± 3.619 min (standard error). Both verifiers use the same Astropy periodogram with independent coefficient fits. This sensitivity test has an explicit frequency grid and differs from an earlier exploratory estimate. |
| TESS primary residual and joint period | +0.756 ± 1.808 min about the Kepler line. Joint weighted period 5.177568482 ± 0.000001083 days. The N = 1300 calendar predictions in §4 use the Kepler-only fit and Astropy TDB conversion. |

Both scripts reject all 30 distinct shifted pairs (15 per mission). The shoulder overlap at j = 1, 15 and the primary-only pass at Kepler j = 7 are discussed in §3. Both enumerate paired sign permutations and resample observing blocks. The three-method range excludes a separate exploratory linear regression. The Gaia-to-Kepler dilution calculation is a proxy with passband and aperture uncertainties.

## Public archive replay

`python3 fetch_public_data.py --list` prints the exact GET URLs and VizieR batch POST bodies, using the original frozen KOI order and MAST filenames. The fetcher isolates the historical shortlist identifiers in `KOI_REPLAY_IDS` and `GAIA_REPLAY_IDS`. The extra KIC and Gaia IDs preserve the exact original batch queries, including unrelated frozen rows. Timing uses KOI K00983.02 and the selected field’s A/B pair only.

The external manifest has SHA-256 `c04f5d208c300e913463590a200a2aaccf66c3a2976aeedbf0f802ae973dbbd9`. It covers the original archive responses. The separate package manifest covers the distributed code, paper, figure, results, documentation and external manifest.

A fresh retrieval on December 13, 2026 obtained all 52 products after retrying transient VizieR database errors and an incomplete response. Of these, 33 matched directly and 19 matched after restoring metadata or row order. The restored files passed all 52 original hashes. Both reductions using those files reproduced the saved JSON and the primary reduction reproduced the SVG byte for byte. All 859 shared numbers agreed. The offline and damaged-copy checks passed again.

For each of the nine fresh TESS products we also compared TIME, QUALITY and FLUX directly with the original FITS arrays. All were identical. The Gaia DR4 and SIMBAD bibliography rows agreed after sorting. The original and restored data files are excluded from the distribution.

The fetcher retains the responses in `replay/`. Reconstruction uses original VizieR and NASA request timestamps, catalog row order, TESS FITS checksum cards and ZIP timestamps. It recomputes the ZIP cyclic redundancy checks. It never substitutes photometric measurements. A full SHA-256 match against the original manifest is mandatory for each file before the reconstructed directory is installed. Later catalog updates or changes in archive output can prevent a match.

| Frozen names | Source |
|---|---|
| kplr…targ.fits.gz, cert.pdf | MAST Kepler pixels Q0–17 and DR25 TCERT vetting report |
| s14.zip through s75.zip, nine files | MAST TESSCut 7 × 7 cutouts |
| kois.csv, cumulative, koi, dr25tce, q1_q17_dr25_sup_koi | NASA Exoplanet Archive |
| dr3, 11607193.dr4, vari_classifier_result, vari_eclipsing_binary | ESA Gaia TAP |
| allg, allv, applied, zcat, keb, abd, cough | CfA VizieR mirror, including VSX snapshot and the literature tables |
| 11607193.keb, 11607199.keb | Villanova Kepler EB catalog pages |
| sim, simrefs, nedcone, arxiv, arxiv2 | SIMBAD TAP, NED TAP, arXiv metadata |
| 11607193.wide | IRSA ZTF photometry |

Unsuccessful access is not a negative catalog result. Direct VSX responded 403. ADS search returned no usable page and the ADS API required authorization (401). The NASA FPWG data request returned 520. Gaia epoch queries failed at the data service. The early phase and the association with B are documented prior art.

## Verification limits

AI assisted with code, analysis, writing and independent technical checks. The two implementations share input data, coordinate conventions and scientific libraries. Their agreement checks numerical reproducibility. It cannot establish that all physical or calibration biases have been removed.
