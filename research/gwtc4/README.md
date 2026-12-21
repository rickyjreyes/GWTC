# Frozen V4 fit across GWTC-1 through GWTC-6

All seven subsets favor the frozen modulation over the KDE by likelihood. The full 344-event statistic is 27.749374. Its **5.275σ fixed-model equivalent is descriptive only**. The reference tail (6.63548 × 10⁻⁸) treats the model as fixed in advance even though 173 events trained it and GWTC-5 was inspected before the final freeze. It cannot establish a 5σ discovery.

## Scores by primary catalog label

Each row adds unique events in the displayed order. Counts reflect the frozen manifest and primary entries with usable chirp masses. For example, only GW170817 carries the GWTC-1 label in this sample. IAS-O3a is separate. Running values use pooled scores and sample sizes, with no addition of sigma values.

| Subset | Role | N | 2 log LR | KDE tail | Nominal σ | Running N | Running nominal σ |
|---|---|---:|---:|---:|---:|---:|---:|
| GWTC-1 | Training | 1 | 0.5538 | 0.18924 | 0.881 | 1 | 0.881 |
| GWTC-2.1 | Training | 40 | 2.0051 | 0.07645 | 1.429 | 41 | 1.594 |
| IAS-O3a | Training | 10 | 1.5831 | 0.09079 | 1.336 | 51 | 2.030 |
| GWTC-3 | Training | 34 | 6.7331 | 0.001583 | 2.951 | 85 | 3.440 |
| GWTC-4.1 | Training | 88 | 1.4222 | 0.06228 | 1.536 | 173 | 3.502 |
| GWTC-5 | Historical | 104 | 9.9502 | 0.0007274 | 3.184 | 277 | 4.722 |
| GWTC-6 | Prospective | 67 | 5.5019 | 0.009548 | 2.344 | 344 | 5.275 |

```mermaid
xychart-beta
    title "Frozen V4 likelihood gain by subset"
    x-axis ["GWTC-1", "2.1", "IAS-O3a", "3", "4.1", "5", "6"]
    y-axis "2 log LR" 0 --> 10
    bar [0.554, 2.005, 1.583, 6.733, 1.422, 9.950, 5.502]
```

The GWTC-4.1+5+6 subtotal gives 16.874273 across 259 events (4.108σ nominal). GWTC-6 alone retains its original Monte Carlo result (p ≈ 0.0084). The table uses the [refined numerical calibration](../../validation/GWTC7/REPRODUCTION.json).

## GWTC-7 threshold illustration

The [registered secondary pool](../../validation/GWTC7/PROTOCOL.md) starts from GWTC-5+6 alone (171 events, 15.452109, nominal 3.955σ). The primary endpoint uses only newly eligible GWTC-7 events. These approximate thresholds for a nominal pooled 5σ are neither forecasts nor new decision rules.

| New N | Required new 2 log LR | GWTC-7 alone, σ |
|---:|---:|---:|
| 50 | 8.475 | 3.195 |
| 60 | 8.657 | 3.128 |
| 67 | 8.772 | 3.098 |
| 75 | 8.893 | 3.076 |
| 100 | 9.199 | 3.052 |

Run `python research/gwtc4/reproduce.py` from the repository root. It verifies the pinned manifest and 21 inputs, matches all 173 training log masses to the KDE centers and checks event names for overlap. It evaluates the frozen scorer on two convolution grids. The tables use 32,768 bins. The script inverts the pooled KDE tail at 2.8665157188 × 10⁻⁷, subtracts the historical score and evaluates the remainder under the new sample's null. Grid rounding ranges exclude model and selection uncertainty.
