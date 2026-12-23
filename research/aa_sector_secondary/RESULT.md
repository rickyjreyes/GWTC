# AA-sector secondary transitions: result

**Verdict: `NO_SUPPORT`** under the rule frozen in `protocol.json`, which was committed and pushed in
`ee16e5c` (2026-12-23T11:37:07Z) before evaluation. It was evaluated once.

## Test

- **Hypothesis H_AA** (math PR 125): k = 9.7 is the 3 → 11 ground transition of the doubly antiperiodic torus
  sector. The other AA transitions then fix where secondary recurrences may appear.
- **Data:** the GWTC-6 cumulative table, primary entries with p_astro ≥ 0.5 (N = 344), ln M_chirp in 40 bins, with
  a degree-7 Poisson baseline.

| Transition | k | ΔD | local p (χ²₂) |
|---|---:|---:|---:|
| 3 → 27 | 5.719 | 25.55 | 3×10⁻⁶ |
| 3 → 19 | 6.808 | 18.69 | 9×10⁻⁵ |
| 11 → 27 | 13.995 | 12.57 | 0.002 |
| 11 → 19 | 22.992 | 0.22 | 0.90 |
| **T (sum)** | | **57.03** | |

| Null | Median / 95% of T | p | Passes (< 0.05)? |
|---|---|---:|---|
| A: Poisson bootstrap from the baseline (10,000) | 6.1 / 14.5 | 0.0004 | yes |
| B: random 4-tuples of k on the same data (10,000) | 43.0 / 73.0 | 0.22 | no |

## What it means

- **The AA frequencies are not special.** They show strong excess over a smooth Poisson baseline. But random
  frequencies in the same range show almost as much (median T = 43), so about 22% of random frequency sets do at
  least as well. The chirp-mass distribution has structure at many log-frequencies that a degree-7 polynomial does
  not absorb.
- **Another sector does better.** This is descriptive only, not part of the decision. The PA sector's transitions
  give T = 62.5 from three frequencies, more than AA's 57.0 from four; PP gives 20.5 and AP 6.1. Most of AA's
  total comes from k ≈ 5.7, a low frequency where baseline misfit concentrates.
- **Scope, as pre-declared.** NO_SUPPORT does not refute H_AA, because the hypothesis does not predict
  amplitudes. It does mean these data give no evidence that the AA transition set is singled out. The primary
  3 → 11 frequency (ΔD = 36.9 at k = 9.672) was excluded from the test as already known.
- **Nothing else changes.** The frozen k = 9.7 protocol, the GWTC-6 PASS and all earlier results are untouched.

Reproduce from the repository root: `python3 research/aa_sector_secondary/evaluate.py` (about 30 s). It checks the
protocol and data hashes before running. Output: `result.json`.
