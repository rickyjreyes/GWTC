# GWTC-4.1 retrospective check

The frozen V4 modulation improves the log likelihood on the GWTC-4.1 training subset by 1.4222 in twice-log-likelihood units. These 88 events contributed to model development. Both rows therefore describe fit on reused data. Neither measures independent significance.

| Sample | N | 2 log LR | Fixed KDE reference tail | One-sided equivalent |
|---|---:|---:|---:|---:|
| GWTC-4.1 training subset | 88 | 1.422165 | 0.06228342 | 1.536σ |
| Same subset plus GWTC-5 and GWTC-6 | 259 | 16.874273 | 0.00001995315 | 4.108σ |

The reference calculation holds the KDE and tilt fixed. It does not replay model selection or account for training reuse. The pooled row includes the same 104 historical and 67 prospective events scored in the [historical reproduction](../../validation/GWTC7/REPRODUCTION.json). GWTC-4.1 remains outside both [registered GWTC-7 endpoints](../../validation/GWTC7/PROTOCOL.md).

## Reproduction

Run `python research/gwtc4/reproduce.py` from the repository root. The script verifies the pinned manifest and 21 inputs, matches all 173 positive finite primary training log masses to the frozen KDE centers, selects catalog version GWTC-4.1 and checks event names for overlap. It uses the existing V4 scorer and KDE convolution offline. The table uses the 32,768 grid. The 8,192 grid agrees to three decimal places in sigma. The printed rounding ranges describe grid resolution only.
