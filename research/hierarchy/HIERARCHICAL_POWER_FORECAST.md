# Independent power and the limits of extrapolation

**Hierarchical power is INCOMPLETE for PL + Peak, two peaks and spline.** A 5σ event count requires the actual distribution of the measured statistic under both a correctly selected null and an alternative. The [calibration gates](HIERARCHICAL_NULL_CALIBRATION.md) preclude those estimates. Multiplying a KDE forecast by an inverse retention fraction would omit changes in both distributions.

## Fixed-size planning under the original KDE

This calculation concerns the original detected-event score alone. Each row treats all events as new and independent of training and earlier observations. It could describe a first look at GWTC-7, or a separate future test such as GWTC-8 with its own advance registration. It supplies no forecast of catalog size or release date. The design sizes are alternatives, never sequential looks at a running catalog.

Each cell gives the approximate percentage probability of a **positive** score and a tail at or below **3σ / 4σ / 5σ** (one-sided). Values printed as 100% are rounded. No new observations were accessed.

| New eligible N | Frozen exponential alternative | Repeat empirical GWTC-6 scores | Average over empirical effect uncertainty |
|---:|---:|---:|---:|
| 50 | 12.71 / 1.52 / 0.07 | 17.63 / 2.92 / 0.21 | 23.82 / 7.42 / 1.46 |
| 67 | 20.12 / 3.14 / 0.19 | 26.64 / 5.65 / 0.54 | 32.79 / 12.92 / 3.41 |
| 100 | 36.48 / 8.60 / 0.84 | 44.99 / 13.91 / 2.04 | 46.72 / 24.50 / 9.56 |
| 150 | 60.34 / 22.49 / 3.78 | 68.76 / 32.02 / 7.69 | 60.56 / 39.71 / 21.34 |
| 200 | 78.05 / 40.42 / 10.35 | 84.30 / 52.08 / 18.26 | 69.09 / 50.94 / 32.50 |
| 300 | 94.86 / 73.13 / 34.44 | 96.96 / 82.17 / 48.66 | 78.59 / 65.10 / 49.34 |
| 500 | 99.86 / 97.60 / 83.20 | 99.94 / 98.93 / 91.08 | 86.61 / 78.19 / 67.55 |
| 750 | 99.99 / 99.96 / 98.98 | 100.00 / 99.99 / 99.67 | 87.20 / 85.08 / 77.78 |
| 1,000 | 100.00 / 100.00 / 99.97 | 100.00 / 100.00 / 99.99 | 87.46 / 87.46 / 83.06 |
| 1,500 | 100 / 100 / 100 | 100 / 100 / 100 | 87.75 / 87.75 / 87.75 |
| 2,000 | 100 / 100 / 100 | 100 / 100 / 100 | 87.90 / 87.90 / 87.90 |

![Independent power, three KDE scenarios](kde_design.svg)

## Approximate additional events for 5σ

| KDE scenario | 50% chance | 80% | 90% | 95% |
|---|---:|---:|---:|---:|
| Exact frozen alternative, discretized | 354 | 481 | 555 | 622 |
| Treat observed score frequencies as fixed | 304 | 421 | 490 | 550 |
| Average over Bayesian bootstrap uncertainty | 305 | 839 | Unreached | Unreached |

Linear interpolation between adjacent [design grid](five_sigma_grid.csv) sizes, through N = 2,000. Counts are rough estimates and should not be interpreted to single-event precision. No crossing is asserted beyond this range. In the uncertainty calculation, 88.5% of the 2,000 draws have positive mean score. Its central 95% range is −0.0551 to +0.2088 per event. For example at N = 300, conditional 5σ power across the draws ranges from effectively zero to nearly one at the central 95% level. The mean of 49.34% conceals large uncertainty. Evidence can decrease with more observations.

## Computation

- Use the archived Gaussian KDE and its original positive exponential tilt. For each N obtain the upper-tail critical score by linear FFT convolution of the rounded per-event law using 2,048 intervals. Include the null half-bin error accumulated over N events plus the registered numerical guard. Impose T > 0 separately. At large N even a negative score may be rare under the null. The positivity requirement then dominates, which explains identical entries across thresholds.
- Convolve the normalized exponential tilt or the equal-weight observed 67 scores, independently. The [numeric table](independent_power.csv) includes empirical rounding bounds and a 1,024-interval comparison. Across the requested sizes and thresholds the largest absolute changes were 0.46 percentage points (frozen), 0.51 (empirical) and 0.20 (uncertainty average), rounded up. Compare [PR 31 empirical simulations](kde_power.csv), 20,000 per size and threshold at the coarser resolution, which used the tail criterion alone.
- Reuse the PR 31 Bayesian bootstrap design with NumPy seed 20261220. Give the 67 scores Dirichlet(1,…,1) weights once per scenario, then use the conditional normal approximation for a future independent sum at its weighted mean and variance. Average the power across draws. The 2.5% and 97.5% quantiles describe scenario sensitivity. The normal approximation applies only to the alternative in this calculation. Its small-N extremes can be inaccurate. Underlying Monte Carlo, population and run-to-run uncertainty are different quantities.
- Historical scores are fixed for a prospective tail. For any known H, the conditional probability that H + T exceeds H + t equals the probability that T exceeds t. The additional count for the conditional cumulative test is therefore the same as for the new catalog. No valid unconditional selection-adjusted historical power has been obtained. No alpha was reassigned.

Run `python research/hierarchy/kde_planning.py` from the repository root. The [earlier forecast](../../validation/GWTC7/POWER_FORECAST.md) and original stopping rule are unchanged. All projections assume a stable detected population and measurement process. None includes a calibrated population-model discovery claim.
