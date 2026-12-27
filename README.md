# A 1.911-Fold Log-Periodic Recurrence in Gravitational-Wave Chirp Masses: Prospective Validation in GWTC-6 and a Frozen GWTC-7 Prediction

Richard J. Reyes | WCT-motivated gravitational-wave catalog research

## GWTC-7 prediction paper (December 21, 2026)

**A 1.911-Fold Log-Periodic Recurrence in Gravitational-Wave Chirp Masses: Prospective Validation in GWTC-6 and a Frozen GWTC-7 Prediction** (27 pages)

[PDF](manuscript/gwtc7/GWTC_Prediction_with_Figures.pdf) · [LaTeX source](manuscript/gwtc7/GWTC_Prediction_with_Figures.tex) · [Figures](manuscript/gwtc7/figures/) · [Zenodo-ready source package (zip)](https://github.com/rickyjreyes/GWTC/raw/main/manuscript/gwtc7/GWTC7_Mass_Ladder_source.zip) · [SHA-256 checksums](manuscript/gwtc7/SHA256SUMS) · [GWTC-7 frozen prediction](validation/GWTC7/)

A separate paper registering the GWTC-7 prediction and reporting results so far: prospective GWTC-6 validation, the 344-event cumulative analysis (5.275σ fixed-model reference, 5.229σ conditional fixed-frequency and fixed-bandwidth calibration, 4.761σ with bandwidth reselection), and the registered GWTC-7 test (commit `cbbb26c`). It does not replace the earlier Zenodo papers ([original, August 26, 2026](https://doi.org/10.5281/zenodo.22118639); [illustrated, September 2, 2026](https://doi.org/10.5281/zenodo.22256802)). The earlier editable source remains in [`manuscript/`](manuscript/).

## GWTC-6.0: successful prospective prediction

**PASS_FUTURE_FROZEN_MODE.** A log-periodic chirp-mass prediction publicly frozen on August 26, 2026, with its future-release protocol frozen on October 14, successfully predicted residual structure in the December 2026 GWTC-6.0 release without parameter retuning.

| Quantity | Result |
|---|---|
| New events evaluated | 67 |
| Frozen frequency | 9.7 |
| Multiplicative recurrence of the relative-density modulation | approximately 1.911 |
| Frozen phase | 1.098 rad |
| Descriptive fitted phase | 1.078 rad |
| Primary 2 log LR | 5.5019 |
| Primary empirical p | 0.0084 |
| Preregistered verdict | PASS_FUTURE_FROZEN_MODE |

The frozen model outperformed the training-only KDE baseline on genuinely unseen observations and passed every original robustness test reapplied unchanged. This is prospective empirical support for the WCT-motivated phenomenological prediction under the declared statistical framework.

[Full validation report](validation/GWTC6_20261217/VALIDATION_REPORT.md) · [Reproducible artifacts](validation/GWTC6_20261217/) · [Original prediction](https://zenodo.org/records/22256802)

The result concerns recurring relative-density modulation across chirp-mass scales, not quantized individual masses or repeated physical waveforms. Its primary significance is approximately 2.4 sigma one-sided. The descriptive phase difference is small, but its bootstrap uncertainty is substantial. Removing the five largest contributors gives p = 0.058; posterior uncertainty attenuates the statistic, while a supplementary post-lock calibrated posterior test gives p = 0.0079 under its stated assumptions. Full hierarchical population inference with injection-calibrated selection and independent researcher replication remain outstanding. The physical mechanism is not uniquely identified.

## Current evidence hierarchy

| layer | current result | interpretation |
|---|---|---|
| Historical GWTC-4 aggregate | nominal `8.0522 sigma` under an independent-uniform p-vector reference | Real descriptive nonuniformity, but the 168 scans are strongly dependent. |
| GWTC-4 dependence-aware N0-N3 nulls | empirical global `0.18-1.52 sigma` for the historical aggregate statistic | The old 168-scan aggregate is not globally calibrated >5 sigma under those nulls; that does not establish a unique physical explanation. |
| Strict frozen holdout V1 | `p = 0.00129987`, `PASS_FIXED_MODE` | Positive fixed-mode holdout evidence. |
| Unbinned KDE V3 | `Delta 2logL = 10.0122`, `8/10000`, `p = 0.00089991`, `PASS_ROBUSTNESS_FIXED_MODE` | The frozen mode survives removal of histogram binning and replacement of the polynomial baseline by a training-only KDE. |
| Structured non-periodic population-null V4 | **`PASS_ALL_STRUCTURED_NULLS`**; worst-case `p = 0.00559944` | The exact frozen `k = 9.7`, amplitude and phase statistic is uncommon under all three declared non-periodic structured-population scenarios. |
| GWTC-6.0 prospective validation | **p = 0.0084**, **PASS_FUTURE_FROZEN_MODE** | Successful frozen prediction on 67 new events; all original robustness tests reapplied unchanged pass. |

## Publication figures

The publication-facing figure set is now kept in [`figures/publication/`](figures/publication/README.md) and is generated from the committed frozen V2/V3/V4 artifacts rather than from the historical exploratory scan.

Regenerate the full SVG + PNG set with:

```bash
python scripts/make_publication_figures.py
```

### Frozen-mode evidence hierarchy

![Frozen-mode evidence summary](figures/publication/publication_evidence_summary.svg)

### V3 training-only frequency localization

![V3 training frequency scan](figures/publication/publication_v3_frequency_scan.svg)

### V4 structured non-periodic null challenge

![V4 structured null challenge](figures/publication/publication_v4_structured_nulls.svg)

The figure directory also contains the strict holdout protocol, the V2 frozen model, and the V2/V3 cross-method frequency comparison. The historical `figures/scan_M_chirp_B30.png` remains preserved as exploratory/historical material and should not be used as the primary visual evidence for the strict `k ~ 9.7` program.

## V4 result

V4 was frozen before evaluation. The evaluator could not scan `k`, refit the residual coefficients, refit the structured population, or change the predeclared selection scenarios on the holdout.

Frozen signal:

- variable: `M_chirp`
- coordinate: `ell = log(M_chirp)`
- `k = 9.7`
- amplitude `= 0.3853480195`
- phase `= 1.0982350915 rad`
- holdout N `= 104`
- observed holdout `Delta 2logL = 9.95018558`

Declared non-periodic null family: continuous broken power law + truncated Gaussian peak, with selection weighting `(Mchirp/Mchirp_max)^gamma` for `gamma = 0.0, 1.5, 2.5`.

| gamma | null >= observed | empirical p | verdict |
|---:|---:|---:|---|
| `0.0` | `55/10000` | `0.0055994401` | `PASS_STRUCTURED_NULL_SCENARIO` |
| `1.5` | `1/10000` | `0.0001999800` | `PASS_STRUCTURED_NULL_SCENARIO` |
| `2.5` | `2/10000` | `0.0002999700` | `PASS_STRUCTURED_NULL_SCENARIO` |

Overall verdict: **`PASS_ALL_STRUCTURED_NULLS`**.

This is a robustness/source-discrimination result, not an independent future-catalog replication, because GWTC-5 had already been inspected in earlier V2/V3 work. The V4 null is also phenomenological rather than a full LVK hierarchical population model with event-posterior propagation and injection-calibrated selection effects.

See:

- `GWTC_V4_STRUCTURED_NULL_RESULT.md`
- `tables/gwtc_v4_frozen_structured_null.json`
- `tables/gwtc_v4_structured_null_result.csv`
- `V4_REPRODUCE.md`

## Why the historical 8.0522 sigma is kept separate

The restored historical analysis contains **168 scans = 56 subset selectors x 3 final-spin pairs**. Its p-vector is strongly nonuniform under an independent-uniform reference, giving the literal nominal `8.0522 sigma` calculation. That number is retained as a descriptive property of the historical scan ensemble.

However, N0-N3 whole-catalog dependence-aware calibrations give only about `0.18-1.52 sigma` for that particular aggregate statistic. The correct conclusion is therefore narrow: the nominal 8.0522-sigma conversion is not a calibrated catalog-level significance for the dependent 168-scan architecture. It does **not** follow that the underlying structure has been causally explained away.

The newer V1/V3/V4 line was built to ask a different question: can a **specific frozen phase/frequency/amplitude mode** predict holdout data and survive progressively stronger non-periodic nulls?

## Core hypothesis

If WCT-style curvature/winding structure appears in gravitational-wave catalogs, it should appear as **stable residual phase organization in physically scale-like variables**, not merely as arbitrary small p-values.

For a positive scale-like variable `z`, define `ell = ln(z)` and test a residual family

```text
A cos(k ell - phi)
```

or equivalently

```text
a cos(k ell) + b sin(k ell).
```

Exploratory scans may search `k`; stronger tests freeze `k`, amplitude, phase, baseline definition, and data split before evaluation.

## Controls and interpretation

The repo retains negative control results, failed robustness branches, historical diagnostics, and model limitations. Bounded/non-scale variables such as `|chi_eff|` are diagnostic-only and cannot produce a primary physical PASS.

The strongest missing conventional challenge is now a **posterior-aware hierarchical population/selection test** using detector injections or an equivalent validated selection model while keeping the residual mode externally frozen. The first prospective future-release test has now passed on GWTC-6.0. Further unseen releases and independent reanalyses can extend this evidence.

## Data and reproduction

Source: official GWOSC Event API. Provenance is recorded in `PROVENANCE.md` and `data/manifest.csv`.

Key files:

- `RESULTS.md` — detailed evidence hierarchy and numerical results
- `METHOD.md` — definitions and verdict rules
- `REPRODUCE.md` — historical diagnostic reproduction
- `V3_REPRODUCE.md` — unbinned KDE fixed-mode robustness
- `V4_REPRODUCE.md` — frozen structured-population-null challenge
- `GWTC_V4_STRUCTURED_NULL_RESULT.md` — V4 result record
- `figures/publication/README.md` — publication figure index and paper placement guide
- `scripts/make_publication_figures.py` — regenerate publication SVG/PNG/PDF figures from committed artifacts
- `TODO.md` — remaining tests

Run the test suite with:

```bash
python -m pytest -q --basetemp=.pytest_tmp
```

The harness retains FAIL/PARTIAL outcomes alongside successful predictions to support reproducibility and further physical discrimination.

## Historical October 15 maintenance: #15 and future-release readiness #18

The following records describe the October 15 status, superseded for future-release availability by the completed GWTC-6.0 validation above.

- [Historical Nyquist annotations](docs/NYQUIST_HISTORICAL_ANNOTATIONS.md)
  document that the preserved B=20 exploratory k≈32.70 maximum exceeds its
  sampling limit (approximately k_N=14.14). Generate the separate derived
  annotation table with `python scripts/annotate_legacy_nyquist.py`. Frozen
  V1/V3/V4 and historical scans are not reinterpreted or overwritten.
- [Future-replication protocol](docs/FUTURE_REPLICATION.md) and the non-scoring
  `python scripts/check_future_gwtc_readiness.py` document issue #18. Until
  an independently verified first official cumulative post-GWTC-5.0 catalog
  with genuinely new physical events exists and its manifest is timestamped
  BEFORE evaluation, status is **EXTERNALLY_BLOCKED_NO_UNSEEN_RELEASE**.
  No future-catalog statistic has been evaluated.


### GWTC #18 — official, non-scoring release-index audit

Download the current [GWOSC catalog-index JSON](https://gwosc.org/api/v2/catalogs?format=json) and run `scripts/audit_official_future_catalog_index.py` as documented in [FUTURE_REPLICATION](docs/FUTURE_REPLICATION.md). The raw snapshot is checksum-recorded. This does not score a new event, establish chronology automatically or supersede the locked future experiment. As of the October 15 check the official index contains no numbered post-GWTC-5.0 release, so #18 remains externally blocked.

## GWTC-7 prospective protocol

[Protocol and execution](validation/GWTC7/PROTOCOL.md) · [Power forecast](validation/GWTC7/POWER_FORECAST.md) · [Historical checks](validation/GWTC7/REPRODUCTION.json)

No GWTC-7 result is reported. The WCT-motivated log-domain residual is a diagnostic of a specified reference density. It does not prove WCT and does not replace LVK population inference.
Any physical interpretation requires independent confirmation.

## Licence

**All rights reserved.** You may run this repository for non-commercial scientific review,
verification and replication, and publish what you find, including criticism. Any other use,
including commercial use and redistribution, needs the author's written permission, and no patent
licence is granted. The [LICENSE](LICENSE) has the full terms. It is a custom licence that legal
counsel has not yet reviewed.

Gravitational-wave catalogue data keep their own terms. Third-party material and works published
elsewhere keep their own licences.
