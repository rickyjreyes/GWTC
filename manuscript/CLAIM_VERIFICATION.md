# Numerical claim-to-source verification (2026-12-20)

This is a review of existing archived outputs, not a scientific rerun. All Gaussian equivalents reported are one-sided. Links pin the source state.

Source keys:

- [V6 report](https://github.com/rickyjreyes/GWTC/blob/b3238ec7bd95afa8284ec9693112dddb666af000/validation/GWTC6_20261217/VALIDATION_REPORT.md), with historical implementation controls, chronology, phase, selection and PE diagnostics.
- [V7 reproduction](https://github.com/rickyjreyes/GWTC/blob/cbbb26c6695309109a1565c2bd1e8bc88826b190/validation/GWTC7/REPRODUCTION.json) (array items in GWTC-5, GWTC-6 and pooled order).
- [V7 protocol](https://github.com/rickyjreyes/GWTC/blob/cbbb26c6695309109a1565c2bd1e8bc88826b190/validation/GWTC7/PROTOCOL.md), [forecast](https://github.com/rickyjreyes/GWTC/blob/cbbb26c6695309109a1565c2bd1e8bc88826b190/validation/GWTC7/POWER_FORECAST.md).
- [Original V2/V3 illustrated paper](https://doi.org/10.5281/zenodo.22256802).

| Claim | Archived value | Source and status |
|---|---|---|
| Historical GWTC-5 V4 | N=104; T=9.950185579607101; p=0.000727351948265963; z=3.1835710855305464 | V7 reproduction item 1, fft; historical; verified |
| GWTC-6 prospective | N=67; T=5.501922928433937; 83/10000; p=0.008399160083991601; z=2.391092497750757 | V6 report §4, V7 reproduction item 2 original_seed; verified |
| GWTC-6 refined | p=0.009548333816308367; z=2.3436385575165626 | V7 reproduction item 2 fft; verified |
| Pooled | N=171; T=15.45210850804104; p=3.827236276543972e-05; z=3.9549685335919826 | V7 reproduction item 3 fft; verified |
| Historical FFT discretization | Fine 32768 and coarse 8192; all six bounds in manuscript rounded from respective rounding_range | V7 reproduction items 1–3 fft/coarse; verified |
| MC cross-checks | 75/100000, 952/100000, 8/100000 and pooled 40/1000000; original seed 9/10000, 83/10000, 0/10000 | V7 reproduction original_seed, independent and direct_million; all intervals and add-one estimates transcribed from existing output |
| Frozen tilt | k=9.7; A=0.38534801946867075; phi=1.0982350914698238; a=0.17539820818119706; b=0.34311596388867205; Z=1.051624662201406; h=0.19675997038948742 | V6 report §1, archived V4 artifact, and V7 protocol; verified |
| Descriptive GWTC-6 phase | 1.078 rad; −0.020 rad difference; 68% [−0.45,+0.38], 95% [−0.98,+0.85]; A=0.417 | V6 report §5; refit never entered verdict; verified |
| GWTC-6 eligible roster | 101 release rows, 1 previously known, 33 invalid mass, 67 evaluated | V6 report §2; verified |
| Original controls | V2 10.035425, p=0.00129987; V3 10.012203, p=0.00089991; V4 gamma 0/1.5/2.5 historical p 0.00559944/0.00019998/0.00029997 | Original illustrated paper, V6 report §§3,5; verified |
| GWTC-6 structured scenarios | p=0.0316, 0.0030, 0.0044; V3 0.0080; binned 0.0029 | V6 report §5; verified |
| Posterior and event influence | posterior expected T=2.313, 42% attenuation ratio, 78/10000 p=0.0079; historical 81%; leave-one-out [0.0060,0.0161], five largest removed p=0.058 | V6 report §5; post-lock conditional diagnostics, not full hierarchy; verified |
| GWTC-7 | alpha=.05; T>0; nested p=2.866515718791933e-7, primary only, fixed size at release; 16384 / 8192 calibration, 1e-12 empirical guard | V7 protocol; verified |
| Forecast | All 8 rows of 3/4/5-sigma powers and 3 alternative scenarios | V7 forecast; transcribed; verified |
| Protocol and custody | PR 26 merged; PR 32 open/unmerged at review; distinct from independent human attestation | PRs and V7 protocol; no custodian confirmation |

The user-supplied rounded pooled p-value 0.0000382724 agrees with the archived 3.827236276543972e-05. The difference between the original and refined GWTC-6 significance is solely calibration of the same frozen test. The original paper's V2/V3 values are historical, not new independent tests. No science or prior result was modified.

## Frozen integrity

Compared SHA-256 byte-for-byte in the registration commit, current main base, and revision worktree. Manifest digest: `aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48` (identical). Registration: `cbbb26c6695309109a1565c2bd1e8bc88826b190`. All 21 listed files match. No analysis-code or registered-input changes.

| Registered input | SHA-256 | Status |
|---|---|---|
| `requirements.txt` | `9aadd41474ea4304c324d6714f1546639b5ae7e2f9ea4e7ab5007d5ee56f0b06` | PASS |
| `scripts/build_gwtc_table.py` | `e37594603dead966481df0f4e90370b60c5c256510c19b3bd7dc39c913acdad9` | PASS |
| `scripts/evaluate_future_gwtc.py` | `01705bc9196153bce1d285754624f536507ab9bc16b46cab82411a391893fa53` | PASS |
| `scripts/gwtc_hierarchical_fixed_mode.py` | `ce7ad074252d2580093b0b2de946d367ed2b0414bcf3bd58ad5ec15dec1c8600` | PASS |
| `scripts/gwtc_structured_null.py` | `0d84378d3e17c780cca2eb761afe1fc8a8200328e2711992c90a9111e06bd128` | PASS |
| `scripts/gwtc_unbinned_kde.py` | `f45b46bac1ca4025c88dba840f399686b37c8a1cb0a64c0e50a34acb6282181b` | PASS |
| `tests/test_gwtc7.py` | `6a2810206d163b891e5b1ee40a3941b528c793733529683073dc98b40b8ec668` | PASS |
| `validation/GWTC6_20261217/data/gwtc6_cumulative_clean.csv` | `39c9603c5df14076f6b3a9c74400c217663e685c5706f77fcd1d4713a5bbed71` | PASS |
| `validation/GWTC6_20261217/data/raw/gwosc_allevents_raw.json` | `d1d5ad8caf6911bd0615e1d920bc9852665adb63f14b4d602694adbab912f63f` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/protocols/future_gwtc_v1.json` | `9bc5c9791a5fe2b5ecabe778972b3d90331375017432a7331409f407cf054ddc` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/tables/gwtc_events_clean.csv` | `2e856c7ff99fc081a02ff3a854f21b2cdab6eb2a1c1a7160071b062d67453ac1` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/tables/gwtc_frozen_mode.json` | `d9cd1fae26ba3aa49b3bd46addecddd9e1bc882e4f4032cc0d9073da10d90336` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/tables/gwtc_holdout_manifest.csv` | `90e3ae250f078396d7676cc2abe6169ca06cd7d7d9cea95aaaf5464a1ec43bf7` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json` | `978fe482d4a00ae5c577adb83fd444721bcd9de83692cba4aced0e2cab39904b` | PASS |
| `validation/GWTC6_20261217/frozen_inputs/tables/gwtc_v4_frozen_structured_null.json` | `694480017262182d8825fc479b3df1a8a87d97955ad9466730031bf7a6ea9585` | PASS |
| `validation/GWTC6_20261217/results/gwtc6_included_events.json` | `db516791327c3dd50947b9aa6cc56ff32d5b74a1c0406c82f0f669daf5343938` | PASS |
| `validation/GWTC7/POWER_FORECAST.md` | `d8c7f2ea93ae9cd104d0126a2649e9d855215c5219c33be7e6ac95435c6eff52` | PASS |
| `validation/GWTC7/PROTOCOL.md` | `7bbda2eed1a5c6fc07490e44176e15a3a4898a205198946c1be6ea80a29e5a5f` | PASS |
| `validation/GWTC7/REPRODUCTION.json` | `f7548ebb34a5f9ba522508e404e2783a5257a9408a99c4231bb503af76c180f6` | PASS |
| `validation/GWTC7/calibration.py` | `b7be4ffdd2df69543fa2d0f8f64376c9dc778298f589cfd2b573278cf62193fa` | PASS |
| `validation/GWTC7/run.py` | `a4b52a5ad3a0ffa01aad210e980c3ae6dcd24a37b5492b3197db449ecf8fa6fb` | PASS |

## Bibliographic verification

Checked author/title/venue/year against the source catalog/publisher records, correcting the manuscript's generic GWTC citation and Li/Huggins entry.

| Reference | Primary source / bibliographic record |
|---|---|
| GWOSC and GWTC-6 | https://gwosc.org/ and https://gwosc.org/GWTC-6.0/ (archived release sources in V6 report) |
| Reyes, WCT foundation | https://doi.org/10.5281/zenodo.15644222 (Zenodo metadata verified) |
| LVK GWTC-3, GWTC-4.0, GWTC-6.0 population analyses | https://doi.org/10.1103/PhysRevX.13.011048 ; https://doi.org/10.3847/2041-8213/ae771e ; https://arxiv.org/abs/2612.23189 |
| Calcagni and Kuroyanagi | https://doi.org/10.1088/1361-6382/ad1123 |
| Sadiq, Dent and Wysocki | https://doi.org/10.1103/PhysRevD.105.123014 |
| Miller et al. | https://journals.aps.org/prd/abstract/10.1103/f1kr-t6xt |
| Jiawei Li and Jonathan Hunter Huggins | https://doi.org/10.1080/01621459.2026.2649585 |
| Silverman | https://catalogue.library.cern/legacy/1070306 |
| McCullagh and Nelder | https://doi.org/10.1201/9780203753736 |

Reviewed all 16 entries, original DOI history, and the pinned archived data and code references. The published Zenodo record is unchanged. Author approval, optional journal-specific formatting and the independent custodian arrangement remain outstanding.


## WCT equation lineage (source PDF verified against Zenodo file MD5)

These documents all predate the original GWTC manuscript. Publication record dates and exact PDF MD5s were obtained from the Zenodo API and compared with the copies pinned in `geometry_of_resonance` commit `9c7664fe468c5081e7028a4b94bcacff35cee5e0`. This verifies source identity and equation provenance, not astrophysical validity.

| Earlier work (record date) | DOI / equations | Verified PDF MD5 | Connection |
|---|---|---|---|
| JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos (2025-11-20, PDF revised 2025-11-25) | [17715872](https://doi.org/10.5281/zenodo.17715872), (10)-(11) | `26e8408f10c1d7a469c1d664d7bcd926` | Explicit WCT logarithmic cosine ansatz; multiplicative flux link, not the GWTC exponential link. |
| A Curvature-Induced Log-Periodic Deformation of C9(q²) (2026-04-23) | [19705254](https://doi.org/10.5281/zenodo.19705254), (9)-(13) | `6adef4b5d5d620d8ed0e12654d5e3799` | Adapts the WCT harmonic via a change of logarithmic observable, introducing a phenomenological curvature factor. |
| Log-Spectral Structure and Koide-Like Winding Geometry (2026-05-09, PDF revised 2026-05-13) | [20164333](https://doi.org/10.5281/zenodo.20164333), (21)-(22) | `0dd9772e639577db7971d7bf5c02c9ee` | Distinguishes closed-loop phase winding from finite-support observable cycle count. |
| Bin-Stable Log-Periodic Structure in Public NIST Atomic Line List (2026-05-28) | [20435463](https://doi.org/10.5281/zenodo.20435463), (13), (19) | `9226b009e271f62c72a53e062b16f451` | Earlier sine/cosine exponential log-link and active-domain cycle count; normalized density and fixed-sample LR are the corresponding GWTC construction. |

The paper adopts the sine/cosine form of the NIST equation (13), not its printed phase-sign convention in equations (14)-(15). GWTC V4 retains its own exact frozen convention, phi = atan2(b,a) for cos(kx - phi). The original GWTC introduction's plus-sign convention is explained explicitly. No parameters or effects have been transferred between experiments.

The equation lineage establishes the pre-existing functional hypothesis and algebraic normalization, not a first-principles prediction of the selected frequency or phase. The audited source [SPECTRAL_OBSERVABLE_MAPPING.md](https://github.com/rickyjreyes/geometry_of_resonance/blob/9c7664fe468c5081e7028a4b94bcacff35cee5e0/docs/SPECTRAL_OBSERVABLE_MAPPING.md) documents the missing physical forward map. The primary result, prospective protocol and all 21 registered input checksums are unchanged.

## December 21, 2026: publication figure provenance

The renderer checks the pinned manifest, sample identities and counts
(173 training, 104 historical, 67 prospective; 344 unique), frozen score
ledger and posterior receipts. The exact numeric and source-hash record
is `manuscript/figures/scientific_figure_receipt.json`.

| Manuscript figure | Archived source / verified content |
|---|---|
| 1 | Frozen V3 KDE, V4 exponential tilt and 171 GWTC-5/6 point estimates. Common display smoothing only; coordinate warp does not change the density ratio. |
| 7 | `validation/GWTC6_20261217/results/gwtc6_pe_chirp_mass_source.npz` and its retrieval receipts. All 67 event IDs and sample lengths match; 1,084,388 archived posterior draws. Peak heights are normalized for display. |
| 8 | Three samples and fixed KDE normalizer, same frozen coefficient pair and frequency. The GWTC-6 descriptive refit is read from the archived supplementary JSON. Contour is a likelihood-level illustration, not exact confidence coverage. |
| 9 | Frozen per-event scores and extracted archived Tier A/B results in `accumulation_source.json`. The seven catalog totals sum to 27.7493742549078; the source commit and full JSON hash are recorded. The reference bands are pointwise fixed-KDE distributions, not sequential stopping boundaries. |
| 10 | All 344 unique point estimates, frozen KDE and V4 tilt; angular period 2π and log-mass period 0.6477510625958337, mass ratio 1.911237738099027. |
| 11 | Registered `POWER_FORECAST.md` and frozen convolution engine. The display uses 4096 grid intervals and the original full-strength and attenuation mixture scenarios. Forecast values at 67 and 104 events agree with the archived reference to plotting precision. No future observations. |

All six supplied outreach WebPs match the byte-level hashes listed in
the receipt. The cumulative calibration source hash matches the original
file in the pinned main commit `d1750063b1f697c1dfaff0c524fc0595c15c4ff3`.
The manifest digest remains
`aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48`.
All 21 registered inputs match the pinned checksums, the registration
commit and current main. These checks do not create a new scientific test.
