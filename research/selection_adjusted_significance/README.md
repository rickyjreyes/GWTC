# GWTC-1 through GWTC-6: conditional selection-replay audit

Date: 2026-12-21. Isolated retrospective research. No change to the frozen V4 prediction, original GWTC-6 endpoint or GWTC-7 registration. No GWTC-7 data accessed.

## Verdict

The 344-event frozen score is reproduced. Conditional refitting at fixed frequency and bandwidth yields a point estimate of **5.229 sigma** under the frozen KDE generator. Reselecting the bandwidth lowers the estimate to **4.761 sigma**. The complete historical (V1–V4) selection-adjusted significance is **INCOMPLETE**, since no deterministic archival decision rule maps the earlier exploratory analyses, V2 and V3 holdout outcomes to the final V4 model. A V3-only scan was replayed separately and is not a surrogate for that missing rule. These results do not establish a globally calibrated 5-sigma discovery.

| Calibration | Observed T | Raw proposal exceedances | Estimated p | Approx. 95% MC interval | One-sided sigma | Tail ESS | 5-sigma threshold |
|---|---:|---:|---:|---:|---:|---:|---|
| Frozen reference ([earlier convolution](../gwtc4/README.md)) | 27.749374 | N/A | 6.63548e-8 | numerical calibration only | 5.275 | N/A | Descriptive |
| All parameters fixed (independent IS cross-check) | 27.749374 | 604/12000 | 6.9184e-8 | [5.1605e-8, 8.6762e-8] | 5.267 | 59.215 | Above (conditional estimate) |
| A: fixed k,h; refit a,b | 27.749374 | 1770/12000 | 8.5400e-8 | [6.8065e-8, 1.0273e-7] | 5.229 | 92.525 | Above (conditional estimate) |
| B: fixed k; reselect h and refit a,b | 27.749374 | 980/12000 | 9.6422e-7 | [5.9590e-7, 1.3325e-6] | 4.761 | 26.272 | Below (conditional estimate) |
| C: full historical selection | 27.749374 | N/A | INCOMPLETE | N/A | N/A | N/A | Unresolved |

The reference uses the same 173 events that estimated the alternative and baseline; its fixed-model tail is descriptive. The A and B estimates are conditional parametric-bootstrap results under a plug-in no-modulation distribution equal to the original KDE, with 173 new training observations and 104+67 new evaluation observations in each replicate. They adjust particular estimation steps only. Intervals quantify sampling error using an approximate normal interval for the importance-weighted mean, not a rigorous finite-sample confidence guarantee or uncertainty in the null itself.

## Frozen provenance and observations

Base commit [3bfa646](https://github.com/rickyjreyes/GWTC/commit/3bfa646d84569d702c50e8fc34172fcc7836386c). The pinned GWTC-7 manifest SHA-256 is `aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48`. Independently checked 21/21 input SHA-256 hashes from raw repository bytes. The loader verifies primary identities and 344 unique names; training log masses match the 173 frozen KDE centers within 1e-12; the 104 and 67 evaluation masses match the cumulative archived table. Counts are as defined by the existing frozen input records, not entire-catalog totals.

| Primary catalog | N | Frozen 2 log LR |
|---|---:|---:|
| GWTC-1-confident | 1 | 0.553751995 |
| GWTC-2.1-confident | 40 | 2.005113035 |
| IAS-O3a | 10 | 1.583130402 |
| GWTC-3-confident | 34 | 6.733105349 |
| GWTC-4.1 | 88 | 1.422164966 |
| GWTC-5.0 | 104 | 9.950185580 |
| GWTC-6 | 67 | 5.501922928 |
| Total | 344 | 27.749374255 |

Frozen k=9.7, A=0.38534801946867075, phase=1.0982350914698238, a=0.17539820818119706, b=0.34311596388867205, Z=1.051624662201406, h=0.19675997038948742. The independently implemented constrained optimizer reproduces a and b within 2e-8 and T within 6e-8. Reselecting the observed bandwidth returns the same h to floating-point precision.

## Mathematical implementation

Let x = ln(Mc/Msun), n=173 and N=344. For a training vector y and bandwidth h, define the Gaussian KDE g(y,h) and the frozen-family ratio

```
f(x)/g(x) = exp(a cos(kx) + b sin(kx)) / Z(y,h,k,a,b)
Z = mean_j E_G[exp(a cos(k(y_j+hG))+b sin(k(y_j+hG)))]
T = 2 sum_all (a cos(kx) + b sin(kx) - log Z).
```

The original 40-node Gauss-Hermite evaluation is retained for fitting Z. With U=(cos(kx),sin(kx)), the objective on the training data is theta·mean(U)-log Z; its gradient is mean(U)-E_theta U and Hessian is minus Cov_theta(U). We use bounded projected Newton steps, [-3,3] for each coefficient, with line search and an explicit projected-gradient convergence check. This is an independent implementation of the original objective, bounds and quadrature, **not** an invocation of SciPy's historical L-BFGS-B executable. The observation agrees with the frozen coefficient artifact. Maximum direct 40-node quadrature comparison error in the saved runs is approximately 5.1e-15, and maximum fixed-k projected-gradient residual is approximately 3.0e-10.

For efficiency, expand exp(a cos t+b sin t) in its modified-Bessel Fourier series through harmonic 20 and compute moments by recurrence. The coefficient box implies A <= sqrt(18); the Bessel series bound I_j(A) <= (A/2)^j exp(A²/4)/j! bounds neglected terms, and direct quadrature checks test the approximation near the fitted solutions. This is not a formal floating-point certificate. For sampling weights use exact Gaussian-KDE Fourier moments exp(-j² k² h²/2) times the empirical center Fourier moment, rather than quadrature aliasing.

Tier A reconstructs the synthetic training KDE with the registered physical bandwidth h; only a,b are estimated. Tier B separately chooses the best leave-one-out log likelihood among Scott bandwidth times [0.5,0.75,1,1.25,1.5,2,2.5] on each new training sample. Both then score the entire replicate with the one trained tilt. This matches the observed use of the training sample in the pooled statistic. GWTC-6 remains unseen during synthetic fitting; GWTC-5 is not used in these two tier fits or selection.

Importance sampling uses a uniform mixture of 216 products of independently tilted train/evaluation sampling densities (9 paired radii × 24 phases, containing the unmodified null). Every draw is exactly from the proposal via rejection sampling from the generator. For a catalog x and proposal component j, the ratio Q_j/P is exp(theta_j·S_train + eta_j·S_eval - n log Z_j - (N-n) log W_j). The mixture density ratio is averaged over all components. The weight w=P/Q and estimator mean(w*1[T>=T_obs]) are unnormalized; no self-normalization or division by the sampled exceedance count occurs. The tail ESS is (sum wI)^2/sum(wI)^2. See `results.json` for raw sums, squares, counts, max weights, seed ledgers and per-batch estimates.

The initial 2,000-trial proposal pilot had poor overall weight coverage and is excluded from the main estimates. For the main 12,000 catalogs the average weight is 0.9591, overall ESS is 1803.3. Largest individual fraction of the tail estimate is 2.7% (A) and 11.8% (B). Approximate intervals are based on empirical second moments of the weighted indicator. A minority of weights dominate B, so the reported precision is provisional; present interval and batch diagnostics, not a certified threshold decision.

## Ordinary simulation cross-check

100,000 independent null catalogs generated directly for fixed-reference and A calibration returned **zero** exceedances of 27.749374, reproducing the preliminary zero count. The exact one-sided 95% zero-count upper bound is 1−0.05^(1/100000) = 2.9957e-5, which does not resolve 5 sigma. Another 3,000 conventional catalogs independently exercised A/B. At attainable cutoffs the estimates were:

| Threshold | A: ordinary proportion (100k) | A: weighted | B: ordinary proportion (3k) | B: weighted |
|---:|---:|---:|---:|---:|
| 5 | 4.0860e-2 | 4.3923e-2 | 4.4000e-2 | 5.1875e-2 |
| 10 | 2.6200e-3 | 2.8882e-3 | 3.6667e-3 | 5.0394e-3 |
| 15 | 1.3000e-4 | 1.4028e-4 | 3.3333e-4 | 4.4550e-4 |
| 20 | 1.0000e-5 | 8.3706e-6 | 0.0000e+0 | 3.6560e-5 |

The fixed-parameter weighted estimate agrees with the earlier Fourier convolution within its MC interval. The moderate-tail checks are broadly consistent at their sampling precision; the crude experiments do not independently resolve the 5-sigma adaptive tail. Three weighted batches have A p estimates 7.0538e-8, 7.7026e-8, 1.0864e-7; B 1.1080e-6, 8.6021e-7, 9.2448e-7. No significance values are added.

![Estimated null survival curves](null_tails.svg)
![Weighted batch convergence](convergence.svg)

## Tier C: what can and cannot be replayed

- The original historical GWTC-4 exploratory ensemble included 168 dependent scans and a different aggregate statistic (README, historical commits including [d1dcdeb](https://github.com/rickyjreyes/GWTC/commit/d1dcdeb61604af455d51252d0d901567ac7c7f8f)). Earlier coordinate, subset, binning and frequency choices are part of this broader discovery history.
- [V2_REPRODUCE.md](../../V2_REPRODUCE.md) records a first all-data polynomial baseline selection before the train/holdout split, followed by the corrected training-only protocol with degrees 3–8, five folds, 40 bins and a frequency search constrained by bin resolution. Archived earlier exploratory choices and the decision to target chirp mass cannot be encoded uniquely from this sequence.
- [V3_REPRODUCE.md](../../V3_REPRODUCE.md) specifies training-only bandwidth selection, 120 equally spaced frequencies [0.5,40], and the maximum training-likelihood fit. V3 was a robustness analysis after V2 saw GWTC-5. The V3 freeze [527f57a](https://github.com/rickyjreyes/GWTC/commit/527f57a658bf3e8106ea7ab01054b0ad57b00859) predates the V3 holdout evaluation [0909b98](https://github.com/rickyjreyes/GWTC/commit/0909b9846711d7c2971a8c790ba5ce12cb9a3053).
- [V4_REPRODUCE.md](../../V4_REPRODUCE.md) documents externally published k=9.7, no scan, and a subsequently frozen V4 fixed mode [a4dd49d](https://github.com/rickyjreyes/GWTC/commit/a4dd49dbfabd0f73579153e73ffb735a5315b54f). No explicit rule determines how earlier fitted frequencies, robustness outcomes or selected coordinates are translated into 9.7 for every possible synthetic history.
- GWTC-6 remains a prospective evaluation relative to the historical freeze ([a840716](https://github.com/rickyjreyes/GWTC/commit/a840716c55428a0b27712aa3161bb73ad9fe05d1)). None of these retrospective pooled analyses changes that record.

A partial replay of the documented V3 rule on the frozen original observations gives k=9.7941176471 (matches V3), training T=12.2858020311, pooled T=28.3652633114. A total of 1,000 weighted catalogs reselect bandwidth and scan all 120 frequencies, with a separate proposal mixture spanning frequency/phase; 500 ordinary catalogs independently replay the same procedure. The weighted estimate is 1.4168e-2 (tail ESS 3.825, 364 raw proposal exceedances), compared with 1/500 ordinary exceedance (ordinary p estimate 0.002; exact binomial 95% interval approximately 0.0000506–0.0111). The weighted estimates differ significantly in precision by batch and the tail ESS is very low. These pilot estimates are not reliable precision significance results. The two diagnostics do, however, show why a scan must be included explicitly. The historical C endpoint remains INCOMPLETE even with more trials because its full algorithm is not documented as an executable selection mapping.

The separate maximum pooled T over the 120-grid frequencies has observed value 28.3945573424, and its weighted pilot tail is 1.9055e-2. This is an intentionally different diagnostic, not a bound or substitute for the complete historical selection-adjusted p-value.

## Structured-null sensitivity (pilot)

The generator is changed to each existing archived V4 broken-power-law + truncated Gaussian peak with relative selection exponents gamma=0,1.5,2.5, using the original 4096-point geometric mass grid and CDF interpolation. Each simulation refits a,b and, for B, the baseline KDE bandwidth just as in the corresponding KDE replay. The structured generator nuisance parameters are held fixed; the results are conditional on these three phenomenological scenarios. Piecewise uniform mass sampling within each interval allows exact harmonic moment integration for importance weights. This is not detector-injection hierarchical calibration.

| gamma | Fixed p (nominal sigma) | A p (sigma) | B p (sigma) | A/B tail ESS |
|---:|---:|---:|---:|---:|
| 0 | 1.6830e-5 (4.147) | 1.8676e-5 (4.123) | 1.0145e-5 (4.262) | 16.247 / 5.258 |
| 1.5 | 1.8273e-10 (6.268) | 3.2858e-7 (4.974) | 9.6928e-8 (5.205) | 12.460 / 2.070 |
| 2.5 | 1.8498e-10 (6.266) | 2.9780e-7 (4.993) | 2.9096e-7 (4.997) | 6.007 / 2.262 |

1,000 weighted catalogs per scenario. All scenario estimates and intervals are included in the receipt. Some tail ESS values are below 10; all are sensitivity pilots rather than final tail certifications. No common 5-sigma conclusion is supported by these results. No selection of the most favorable scenario is permitted.

## Reproduction

Node.js (no external npm dependencies) from the repository root:

```sh
D=research/selection_adjusted_significance
node "$D/calibrate.cjs" --check
node "$D/calibrate.cjs" --smoke
for seed in 21912101 21912102 21912103; do
  node "$D/calibrate.cjs" --ab "$seed" 4000 > "ab-$seed.json"
done
node "$D/calibrate.cjs" --crude-a 21912201 100000
node "$D/calibrate.cjs" --crude-b 21912202 3000
node "$D/calibrate.cjs" --scan 21912301 500
node "$D/calibrate.cjs" --scan 21912302 500
node "$D/calibrate.cjs" --crude-scan 21912303 500
node "$D/calibrate.cjs" --structured 21912400 1000 0
node "$D/calibrate.cjs" --structured 21912401 1000 1.5
node "$D/calibrate.cjs" --structured 21912402 1000 2.5
python -m pytest -q
```

The simulation and integrity checks were actually executed in a JavaScript runtime with source data obtained from GitHub. The requested workspace executor failed to start; the independent implementation and receipt were therefore generated through the available JavaScript execution tool and repository connector. The full Python test suite could not be executed locally. The added regression test invokes the Node smoke test when Node is installed. Hosted CI, where available, is the remaining integration check. The initial proposal-pilot receipt is retained separately and not included in the three primary weighted batches.

## Final interpretation

The frozen 5.275-sigma equivalent still describes the all-event statistic and is reproduced. The conditional A estimate remains above 5 sigma under its assumptions. Under B, bandwidth selection alone changes the estimated significance to below 5 sigma. The complete earlier model-selection chronology is not uniquely replayable, and no scan or structure pilot supplies that missing correction. The original GWTC-6 prospective p-value and the GWTC-7 registered protocol remain as originally defined. This retrospective audit is not a replacement endpoint and establishes no discovery claim.
