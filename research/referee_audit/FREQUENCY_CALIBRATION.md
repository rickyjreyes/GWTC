# Retrospective conditional frequency-profile coverage calibration

The existing local profile uses the grid k=7..13, step 0.05, profiling over the two harmonic coefficients against the fixed archived training KDE. The original drop-3.84 regions are nominal only. Here we simulate at the frozen model and at the local maximum likelihood fit for each sample size (173, 104, 67). Each scenario uses 2,500 parametric bootstrap catalogs for calibration and a separate 2,500 for validation, retaining the same restricted scan and nuisance refit. Catalogs are independent draws from the normalized tilted KDE via rejection sampling. All three observed profiles match the prior implementation (three profiles, 121 values each, absolute tolerance 1e-7). The 48-point wrapped-phase quadrature is accurate at these frequencies and bandwidth, as checked against the prior 256-point implementation on the observed profiles.

The 3.841459 cutoff has simulated validation coverage from 85.08% to 91.88%, below 95%. For each scenario, use a conservative order statistic chosen using the binomial(2500, 0.95) 99th percentile + 1, a one-sided distribution-free Monte Carlo tolerance bound for the 95th percentile **of the simulated model-specific statistic**, not a confidence statement about the astrophysical model. For each dataset take the larger of the two scenario-specific cutoffs. This provides the following simulation-calibrated conditional local-grid regions:

| Dataset | Local k | Cutoff | Accepted grid regions | Validation coverage at local fit | Validation coverage at frozen model |
|---|---:|---:|---|---:|---:|
| Training | 9.75 | 5.2005 | 8.85–10.65 | 95.72% | 95.92% |
| GWTC-5 | 9.95 | 5.9099 | 8.45–11.55 | 96.60% | 95.76% |
| GWTC-6 | 10.85 | 6.4493 | 7.00–7.50 and 9.50–11.95 | 97.76% | 95.56% |

Monte Carlo binomial coverage intervals are in the JSON receipt. GWTC-6 includes a disconnected component that reaches the lower scan boundary; do not present its endpoints as a single symmetric CI. The frozen k=9.7 is inside the calibrated regions for all three samples, but this does not establish a uniquely preferred frequency. The GWTC-6 local maximum remains outside 9.5–10.0. The registered frozen KDE likelihood-ratio result and all prospective artifacts are unchanged.

**Limitations:** Calibration is conditional on the frozen KDE and two specified generating alternatives per sample. It is not a uniformly coverage-valid confidence set for arbitrary nuisance parameters, zero modulation, global frequency search, estimated KDE (especially reuse of training data), selection effects, or event-level mass uncertainties. The local-MLE scenario is retrospective and plug-in. Model misspecification remains unresolved. A full interval requires pointwise nuisance-aware calibration or a justified uniform bound across the relevant population model family.

Reproduce from repository root:

```sh
OPENBLAS_NUM_THREADS=1 python research/referee_audit/calibrate_frequency.py --method conservative
OPENBLAS_NUM_THREADS=1 python research/referee_audit/calibrate_frequency.py --method empirical
```
