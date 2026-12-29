# GWTC referee investigation (2026-12-29)

**Status: DRAFT / substantive methodological challenge remains open.** All new tests are retrospective. Historical frozen files, scores, protocols, and publications are unchanged. No GWTC-7 data have been obtained or scored. Do not use this audit to update any registered prediction.

This audit addresses Richard J. Reyes's original [Zenodo publication](https://doi.org/10.5281/zenodo.22118639), the [illustrated revision](https://doi.org/10.5281/zenodo.22256802), and [December 21 publication](https://doi.org/10.5281/zenodo.25506439). All three PDFs and their Zenodo metadata were retrieved and checked; see `zenodo_receipts.json`. Repository anchor: `9b6581ee5ddc3674f77bfa692941c5b0159ec586`. Full clone: 247 reachable historical commits across 24 remote branches at time of inspection. The report traces the relevant commits; it does not claim every file or abandoned experiment has been independently audited.

## Headline

The archived primary GWTC-6 frozen score reproduces exactly: 67 observations, 2 log LR = 5.5019229284, 83/10,000 exceedances, add-one p = 0.00839916. Independent wrapped-normal integration reproduces the KDE normalizer within 4.9e-9 and the fixed score within rounding. The original statistic remains a valid conditional test of the **specified frozen detected-event density** given its assumptions.

**However, the stronger source-discrimination claim is not supported by the new population-model challenge.** A five-component Gaussian mixture in log chirp mass, selected by five-fold CV entirely on the 173 training observations (candidate components 1–6), has higher predictive log likelihood than the tilted KDE in both later samples. In 200,000 simulated catalogs per sample from that fitted non-periodic-in-form mixture the original fixed statistic is not unusual: GWTC-5 p = 0.28893, GWTC-6 p = 0.40961. These are conditional retrospective model-stress p-values, not new prospective p-values. A flexible mixture can encode recurring peaks; it does not establish any particular astrophysical channel. It demonstrates that the frozen statistic does not distinguish log-periodicity from all credible flexible descriptions of the detected population. The physical mechanism remains unidentified. Even the training-BIC-selected three-component mixture predicts both samples better and gives a GWTC-6 fixed-score tail around 0.075 (20,000 simulations).

| Model | GWTC-5 log L (104) | GWTC-6 log L (67) |
|---|---:|---:|
| Frozen KDE | -76.971 | -60.546 |
| Frozen tilted KDE | -71.996 | -57.795 |
| Three-component lognormal mixture | -69.470 | -56.795 |
| Four-component lognormal mixture | -65.051 | -55.055 |
| Five-component lognormal mixture (training CV winner) | -65.403 | -55.453 |
| Training-CV-selected penalized spline | -72.587 | -58.921 |

All scores use the same log-mass measure. The model classes were considered after the primary results were public, so the comparison is a retrospective challenge. Selection-corrected hierarchical evaluation remains essential. Report all mixture orders, not only the strongest comparison. See `population_checks.json`, `results.json`.

## Reproduction and outputs

Run Python with NumPy, pandas, SciPy, Matplotlib and scikit-learn installed (audit dependencies in `requirements.txt`).

```bash
OPENBLAS_NUM_THREADS=1 python research/referee_audit/independent.py
OPENBLAS_NUM_THREADS=1 python research/referee_audit/population_checks.py
OPENBLAS_NUM_THREADS=1 python research/referee_audit/permutation.py
OPENBLAS_NUM_THREADS=1 python research/referee_audit/verify_receipts.py
python research/referee_audit/check_independent.py
python -m pytest -q --basetemp=/tmp/gwtc-referee-tests
```

- `independent.py`: independent fixed-score reproduction, wrapped Gaussian quadrature, full coarse and local likelihood profiling, conditional bootstrap, bandwidth and binning sweep, data-vs-model plot, alternative density simulations.
- `population_checks.py`: training-only CV/BIC and alternative predictive likelihoods; fixed-score calibration under CV-selected mixture; coordinate change and missing-event checks.
- `permutation.py`: synthetic calibration illustrating the danger of nonexchangeable regression residuals.
- `verify_receipts.py`: regenerate numerical verdict fields from the underlying primary JSON and frozen rule; independently reproduce PE posterior-expected score and verify registered GWTC-7 manifest digest.
- `profiles.csv`, `bandwidth.csv`, `binning.csv`, `bootstrap.csv`: complete declared sweeps. Binned optimizer failures are counted and failed candidates excluded from maxima; unequal-bin grids use conservative maximum-spacing cap, not a formal Nyquist theorem.
- `parameter_contours.png`: local likelihood surfaces conditional on archived KDE, separately for training and both holdouts. Not confidence contours; frequency is unidentified at zero amplitude and baseline estimated from training.
- `figure2_with_counts.png`: original Figure 2 probability curves alongside the 173 underlying training observations.
- `v1.csv`, `v3.csv`, `v4.csv`, `gwtc6_evaluator_replay.json`, `registered_calibration_replay.json`: isolated reruns with archived bytes and original seeds.
- `verification.json`, `test_receipt.txt`, `figure_replay_receipt.txt`, `zenodo_receipts.json`: receipts. The existing full suite passed 163 tests, and three additional independent smoke tests passed. Existing retrospective calibration verifier reproduced T=27.7493742549 and verified all 21 frozen files (selection_calibration_check.json); the full rare-tail importance-sampling runs were not repeated. Raw-data builder independently reproduced all 671 and 772 entry rows, comparing sorted data frames at 1e-12 tolerance.
- `MANUSCRIPT.md`: replacement methods and results draft, not a substitute for full population inference.
- `REFEREE_MATRIX.md`: point-by-point adjudication and unresolved gates.
- `RESPONSE_DRAFT.md`: suggested response, not posted.

Model-group comparison scripts use post hoc design choices (candidate GMM orders 1–6, penalty grid, seed, spline support, conditional bootstrap, binned sensitivity grid). They are disclosed, not preregistered; no model comparison is claimed as a new discovery. Frequency scanning/refitting on historical holdouts was solely descriptive.

## Unresolved work

1. Official injection and event-level joint PE/priors must be integrated under consistent measures and actual catalog/PE eligibility. The official release documentation was retrieved: [cumulative GWTC-6 injections](https://zenodo.org/records/22286569), [O4abc injections](https://zenodo.org/records/22286580), [GWTC-5 cumulative injections](https://zenodo.org/records/19500052), [GWTC-6 PE](https://zenodo.org/records/24406113). The 1.2 GB cumulative injection files and 4.38 GB O4abc realized sample files were not integrated. Per-event marginal chirp samples are insufficient for the full population likelihood. **Availability of injection data is not the same as completed selection correction.**
2. Expand competing physically specified population models (mass ratio, redshift, spins and formation channels), GP density models, and parametric calibration that repeats the complete training model-selection process within each synthetic catalog.
3. Validate unconditional frequency coverage with joint nuisance and training-fit uncertainty, and reconcile event-mass uncertainty in source vs detector frame. The conditional bootstrap here is incomplete.
4. Audit all original legacy scanner inputs and all figure pixels, including old posterior-scan data availability and exact figure versions; current figure generators ran in an isolated checkout, not a proof that every published pixel matches.
5. Independently confirm public push timestamps and blind-access chronology; hashes alone cannot do so. No evidence found for a tracked generator of the narrative `VERDICT.json`.
6. Obtain independent referee review. No merge, manuscript release or claim of exhaustive completion pending these gates.
