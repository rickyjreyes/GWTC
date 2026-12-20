# Historical hierarchical null calibration

**No defensible 5σ result.** The independent GWTC-6 prediction passed its original KDE rule. The original Monte Carlo estimate is 2.3911σ. Finer integration of the same null gives 2.3436σ. Each of the three reduced population comparisons has a positive predictive score. All three remain **INCOMPLETE** for physical significance.

[Historical calibration plan, e26d4c6](https://github.com/rickyjreyes/GWTC/commit/e26d4c6a0090ecdfa8d7a8f9d8c8b590f0c36b80) · [Cumulative analysis](CUMULATIVE_POPULATION_VALIDATION.md) · [Power](HIERARCHICAL_POWER_FORECAST.md) · [Machine-readable gates](null_gates.json) · [Reproduction](REPRODUCE_CALIBRATION.md)

## Frozen test and arithmetic

Richard J. Reyes's [prediction](https://doi.org/10.5281/zenodo.22256802) uses x = ln(source-frame chirp mass / solar mass) and the relative density exp(g), where g = 0.38534801946867075 cos(9.7x − 1.0982350914698238). The archived KDE uses the original coefficients, bandwidth 0.19675997038948742 and normalizer 1.051624662201406. Test statistic T is twice the joint log likelihood ratio. The exponential tilt is the sole target of this extension. PR 31's [linear diagnostics](diagnostics.csv) remain available and count toward multiplicity. No frequency search or alternative mass coordinate entered this analysis.

All 21 registered hashes and the [training lock](training.json) were verified. The [archived KDE replay](../../validation/GWTC7/REPRODUCTION.json) reproduced byte for byte. These are upper-tail probabilities under **one specified detected-mass KDE**.

| Cohort | T | Original exceedances | Independent MC | 95% binomial interval for independent MC | FFT p | One-sided σ | Interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| GWTC-5, 104 | 9.950186 | 9/10,000 | 75/100,000 | 0.000590–0.000940 | 0.000727352 | 3.184 | Retrospective |
| GWTC-6, 67 | 5.501923 | 83/10,000 | 952/100,000 | 0.008927–0.010141 | 0.009548334 | 2.344 | Original PASS |
| Both, 171 | 15.452109 | 0/10,000 | 40/1,000,000 | 0.00002858–0.00005447 | 0.0000382724 | 3.955 | Nominal, historical selection unresolved |

The original GWTC-6 add-one p is 84/10,001 = 0.00839916, with exact 95% interval [0.006616, 0.010279] for the underlying exceedance probability. The independent add-one p is 953/100,001 = 0.00952990. Both intervals contain the refined estimate. They are measurements of the same tail. For the pool the separate 100,000 trial draw gave 8 exceedances. The direct million gives 41/1,000,001. The original zero count had a 95% upper limit of 0.000369.

The registered FFT algorithm integrates a wrapped Gaussian phase law and convolves rounded scores. At 32,768 intervals the GWTC-6 rounding bracket is [0.00953896, 0.00955744] and the pooled bracket is [0.0000381803, 0.0000383657]. Both agree with the coarser 8,192-interval checks. The nominal pooled p is about 134 times the one-sided 5σ cutoff. More KDE trials cannot bridge that gap. [Tail data](kde_null.csv) are sampled survival curves, with observed thresholds included. Empirical MC intervals, discretization bounds and uncertainty about the physical null address different questions.

![KDE survival curves](kde_tail.svg)

## What the population data establish

| Baseline | GWTC-6 T | T/event | KDE gain retained | T after each deletion | Minimum PE ESS | Minimum injection ESS | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| PL + Peak | 1.784473 | 0.026634 | 32.43% | 1.200 to 2.638 | 105.7 | 66,210 | INCOMPLETE |
| Two peaks | 5.037916 | 0.075193 | 91.57% | 3.438 to 5.883 | 120.8 | 43,912 | INCOMPLETE |
| Spline | 3.870140 | 0.057763 | 70.34% | 3.231 to 4.666 | 199.6 | 24,730 | INCOMPLETE |

Retention divides T₆ by 5.5019229284. All numbers in this table are reproduced on the full roster. The [population data](population.csv) leave p and σ empty for both the prospective cohort and the retrospective pool. Inference is blocked even though the likelihood is computable.

![Single-event influence on three positive conditional gains](population_gain.svg)

The largest O4c score decreases after deleting a single event occurred for GW250830_102418 (PL + Peak and spline) and GW250725_040944 (two peaks). As a deletion diagnostic only, the scores without GW250206_212530 would be 1.8862, 4.9078 and 3.9161. That candidate is decisive for model support, but its individual score does not explain the three positive signs.

The original grid contains 16 combinations per family. It varies the primary slope, conditional mass-ratio exponent, redshift evolution and peak fraction or spline strength. It holds the peak shapes, spline pattern and 1% low-mass component fixed. See the [full PR 31 specification](HIERARCHICAL_VALIDATION_REPORT.md). The low-mass extension keeps the sample evaluable, but its mixture weight has no independent population calibration. The spline has only two template strengths. These are limited conventional comparisons. Their adequacy as complete LVK populations has not been established.

The [previous cross-family check](sensitivity.csv) found the unmodulated spline ahead of unmodulated PL + Peak by 19.062 on the twice-log scale, more than any within-family gain. The modulated two-peak model trailed the unmodulated spline by 5.559. The [previous 5,000-draw event sensitivity ranges](sensitivity.csv) include negative gains in every family. A positive conditional comparison alone cannot distinguish unmodeled conventional structure, a periodic residual or sampling variation. Even a significant residual would require separate evidence for WCT as a cause.

## Measurement and sampling priors

Use only the [171 verified PE sources](provenance.json). Check every original decoded chirp mass, q, z triple by SHA-256 and record separate hashes of spin arrays and selected analytic priors. These are column checks on ranged HDF5 reads. Expected file MD5s from the release index are not whole-file verifications of those large files.

All 2,806,673 joint draws passed the mass and spin range checks and the inferred luminosity-distance check. The [prior ledger](event_priors.csv) covers 1,722,285 O4b and 1,084,388 O4c draws. All 171 selected labels have uniform-in-components chirp and mass-ratio priors and UniformSourceFrame distance under Planck15_LAL. The lower q bound varies from 0.0401 to about 0.1667 and the upper distance bound from 500 to 30,000 Mpc. For GW240925_005809 the selected C01 label supplies no separate component constraints. We check the declared chirp and q limits and record the absent constraints. The other 103 O4b labels are C00. Of the 171 labels, 170 use the isotropic precessing reference with independent magnitudes uniform to 0.99. One is aligned.

Uniform detector-component masses give a Jacobian m₁(1+z)² in source primary mass, q and z. A source-time uniform comoving prior cancels a common dVc/dz divided by (1+z) inside the declared event measure. The analytic priors have event-dependent bounds. Passing a sample range check cannot prove the likelihood outside those bounds negligible. The [Planck15_LAL convention](https://gwpopulation-pipe-813ba5.docs.ligo.org/_modules/gwpopulation_pipe/utils.html) uses H₀ = 67.90 and matter fraction 0.3065. We check inferred luminosity distances with that convention. The locked detector integral uses 0.3089. Exact cosmology, waveform and reference-frequency consistency remain unverified. No change to the original grids was made.

For GW250206_212530 the largest sampled source secondary is 2.24691 solar masses. A BBH-only secondary cutoff of 3 leaves zero empirical support. Its released aligned-spin analysis uses projected-spin priors with underlying magnitude limits 0.5 and 0.05. The sample tilts occupy the spin axis. A continuous isotropic spin law places probability one off that axis. Importance reweighting cannot create that missing support. Retain the event. A justified joint NSBH/BBH rate, spin and measurement model or a validated compatible PE reanalysis is needed.

## Detector selection fails an identity check

Using archived **catalog** probabilities and FAR, the PR 31 search proxy inside the O4b and O4c campaign windows returns 104 and 67 events respectively. O4b agrees by name. O4c agrees only in count. The [identity audit](eligibility.csv) finds two discrepancies.

| Event | Published p_astro | FAR per year | Search proxy | Actual mass sample |
|---|---:|---:|---|---|
| [GW250206_212530](https://gwosc.org/eventapi/html/GWTC-6.0/GW250206_212530/v1/) | 0.75 | 2.70 | Excluded | Included, 1.84 solar masses |
| [GW250210_123213](https://gwosc.org/eventapi/html/GWTC-6.0/GW250210_123213/v1/) | 0.91 | 0.94 | Included | Vetoed, no published mass |

The [LVK catalog paper, Table 4](https://arxiv.org/abs/2612.23563) specifically includes the NSBH candidate. The [release page](https://gwosc.org/GWTC-6.0/) documents the veto. The frozen KDE uses actual published masses, with no added FAR cut. This discrepancy concerns the attempted injection normalization. Hard-coding two names cannot recover the probability of publication for a new simulated event.

For the official [O4 search injections](https://doi.org/10.5281/zenodo.22286580) and [Essick et al.](https://doi.org/10.1103/44x3-hv3y), the full file matches MD5 and SHA-256. It records 4,404,136 rows from 1,252,099,745 generated draws. Use month weights, the released source-component and redshift proposal densities and the inverse m₁ Jacobian for q. Conditional on count, constants common to both hypotheses cancel. The raw selection integrals in [grid data](grid_integrals.csv) omit such constants and are not absolute efficiencies.

| Window | Stored | FAR < 1/yr | Also passes available p_astro | Difference | Of difference, PyCBC FAR < 1/yr |
|---|---:|---:|---:|---:|---:|
| O4b | 1,643,854 | 508,739 | 493,328 | 15,411 | 15,310 |
| O4c | 1,450,052 | 412,687 | 401,887 | 10,800 | 10,723 |

The [campaign](campaign.json) has FAR for four searches but p_astro only for three. Some ambiguous rows might have qualified. The counts do not establish how many. For a sensitivity check, multiply the proposal-corrected weights by the product over both spins of sin(tilt)/(4π × 0.99) inside the magnitude limit, divided by the released magnitude, polar and azimuthal proposal densities. The matched isotropic event term cancels only under the corresponding PE prior. Keep the incompatible NSBH event unchanged in this **selection-only** perturbation. This measures the impact of changing injection weights. It does not implement a physical mixed spin model.

| Family | PR 31 T₆ | Isotropic selection T₆ | Min O4c isotropic injection ESS | Ambiguous-row outer bounds on PR 31 T₆ | O4c injection jackknife SE |
|---|---:|---:|---:|---:|---:|
| PL + Peak | 1.7845 | 1.7685 | 28,411 | -1.542 to 5.110 | 0.0544 |
| Two peaks | 5.0379 | 4.6937 | 18,969 | 1.810 to 8.313 | 0.0681 |
| Spline | 3.8701 | 3.7867 | 10,848 | 0.630 to 7.131 | 0.0643 |

For the [outer bounds](selection_sensitivity.csv) keep O4b fixed. If each of the 10,800 ambiguous O4c rows could enter with weight between zero and its full importance weight, its nonnegative contribution places each grid normalizer between D and D + U, with U the sum over these rows. Bound each marginal evidence by substituting the two extremes, then combine opposite endpoints for the log ratio. This relaxation ignores the shared membership of each row, so the limits can be loose or unattainable. They are neither confidence intervals nor an envelope for all selection error. They do not cover missing FAR exceptions, vetoes, altered training or PE availability.

### Numerical precision

| Family | Min PE ESS, O4b | Min injection ESS, O4b | O4c PE SE | O4c injection SE | O4c total SE | Including training | Joint SE |
|---|---:|---:|---:|---:|---:|---:|---:|
| PL + Peak | 269.5 | 78,303 | 0.0248 | 0.0516 | 0.0573 | 0.0606 | 0.0962 |
| Two peaks | 331.7 | 51,982 | 0.0246 | 0.0594 | 0.0643 | 0.0749 | 0.1086 |
| Spline | 1126.9 | 29,548 | 0.0271 | 0.0716 | 0.0765 | 0.0765 | 0.1280 |

All SEs refer to log likelihood ratios, before multiplying by two. For each PE event and each run's injection integral, form paired first-order influences across all grid points from the same draws. For each hypothesis weight the normalized draw contributions by its joint grid probabilities, difference the two hypotheses, then sum squared influences with n/(n−1) finite-sample correction. Multiply selection influences by −N. For the training contribution to predictive error use joint minus training probabilities. Sum independent group variances. The 12-block interleaved injection jackknife above provides a second conditional check. See [full precision estimates](precision.csv).

All reduced PR 31 O4c screens fall below 0.1 under the independent-draw approximation. Two-peak and spline joint screens exceed 0.1. With isotropic selection and training uncertainty, the O4c estimates are 0.0856, 0.1041 and 0.1105. These checks do not certify independence of PE draws or exchangeability of injections across detector conditions. ESS here means squared sum of weights divided by sum of squared weights, minimized over grid points and both hypotheses. The posterior grid's own effective template count is a separate measure.

## Why there are zero matched hierarchical trials

The [PE release](https://doi.org/10.5281/zenodo.24406113) describes real events. The injection table supplies true parameters and search responses. It has no corresponding joint posterior draws from repeat parameter estimation, publication decisions or waveform-specific sampling priors for recovered injections. Drawing posterior samples from the real 67 events conditions on their observed data. Treating injected masses as measured without error gives a different statistic. Neither procedure simulates the null distribution of the observed predictive ratio.

The [earlier recovery check](recovery.csv) used 20,000 true-injection catalogs per generator and comparison. For the exponential link, positive scores occurred in 14.38%, 14.52% and 13.98% under the three nulls, versus 86.07%, 86.11% and 86.78% under a planted signal. It used known generating templates and true parameters. Those fractions cannot calibrate a PE-level statistic. We did not rerun that experiment or attach a significance to it.

Under the [existing supplementary rule](GWTC7_PREREGISTRATION.md), all support, provenance, precision and response gates precede any simulations. Require ESS ≥ 20 per event, recovered ESS ≥ max(1,000, 4N), log-ratio MC SE < 0.1, a validated selection and measurement pipeline, and coverage. Keep the six-test Bonferroni correction, one-sided α = 0.05/6 and two-sided Clopper–Pearson error 0.01/6 per contrast. With valid calibration, PASS requires positive T and an upper bound below α. FAIL requires nonpositive T or a lower bound above α. Unresolved intervals or failed prerequisites give INCOMPLETE. Historical analysis cannot obtain prospective status.

Only after the gates pass would simulations draw a shared training-posterior grid point per catalog, propagate independent sources through observing conditions, searches, vetting, PE and publication, condition on 67 eligible events and score the same marginalized likelihood. Count T_sim ≥ T_obs. Use (hits + 1)/(B + 1) and the inverse Gaussian survival function. A first 100,000 would be the prefix of the 200,000 fixed run. No runs were launched because the target experiment is unidentified. No end-to-end null distribution, hierarchical p, significance or physical power exists in this release.

Even zero exceedances in 200,000 would give a simultaneous upper limit of 3.545 × 10⁻⁵. With these fixed family and interval rules it would take at least 148,404,768 zero-hit trials for the upper limit to reach 2.8665157188 × 10⁻⁷ / 6. That is a calculation of simulation precision, unrelated to the number of real events needed. Additional draws cannot correct a mismatched measurement law.
