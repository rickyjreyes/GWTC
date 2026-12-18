# GWTC-6.0 prospective validation of the frozen k = 9.7 chirp-mass prediction

**Final verdict: PASS.** The prospective acceptance criteria in `protocols/future_gwtc_v1.json` are met.

The statistic is positive (2 log LR = 5.502), and p = 0.0084 < 0.05 against 10,000 frozen-model
null catalogs. The test was evaluated once, on a manifest that was committed and pushed before evaluation.

The result is moderate in strength: about 2.4σ, one-sided. It does not survive every stress
test equally well. See §6 for what it does and does not establish.

Validation date: 2026-12-18 UTC. Data snapshot taken 2026-12-18T00:00:59Z.

---

## 1. Prediction provenance

| item | value |
|---|---|
| repository | github.com/rickyjreyes/GWTC (public since 2026-05-25) |
| V4 frozen-mode commit | `a4dd49d` "Freeze GWTC V4 structured astrophysical-null challenge"; merged in PR #7 at **2026-08-26T23:01:00Z** (GitHub server time) |
| future-release protocol commit | `764c0bc` "Preregister fixed-mode independent future GWTC evaluation path (#9)"; merged in PR #17 at **2026-10-14T23:33:26Z** |
| `tables/gwtc_v4_frozen_structured_null.json` | byte-identical at `a4dd49d` and HEAD. LF checkout `99b8dea6…`; as archived (CRLF) **`694480017262182d8825fc479b3df1a8a87d97955ad9466730031bf7a6ea9585`** |
| `protocols/future_gwtc_v1.json` | `9bc5c9791a5fe2b5ecabe778972b3d90331375017432a7331409f407cf054ddc`, unchanged since `764c0bc` on every branch |
| V3 KDE model (pinned) | `978fe482d4a00ae5c577adb83fd444721bcd9de83692cba4aced0e2cab39904b` (CRLF), unchanged since `527f57a` (2026-08-26) |
| historical clean table (pinned) | `2e856c7ff99fc081a02ff3a854f21b2cdab6eb2a1c1a7160071b062d67453ac1` (CRLF). Rebuilding it from the archived raw JSON with the unmodified builder gives a byte-identical file. |
| GWTC-5 holdout manifest (pinned) | `90e3ae250f078396d7676cc2abe6169ca06cd7d7d9cea95aaaf5464a1ec43bf7` (CRLF) |

Frozen values read from the committed V4 artifact:

| parameter | committed value | value in the task statement |
|---|---|---|
| k | 9.7 | 9.7 ✓ |
| amplitude | 0.38534801946867075 | 0.3853480195 ✓ |
| phase atan2(b, a) | 1.0982350914698238 rad | 1.0982350915 ✓ |
| a_cos, b_sin, Z | 0.17539820818119706, 0.34311596388867205, 1.051624662201406 | identical in the protocol (atol 1e-12, checked by the evaluator) |
| observable | ln(source-frame `chirp_mass_source`, M☉) | ✓ |

**Chronology.** The prediction was frozen 2026-08-26 and the protocol 2026-10-14.
GWTC-6.0 became public on 2026-12-16 (Zenodo records created 2026-12-16T08:31–18:40Z).
The repository's own index check on 2026-10-15 found no post-5.0 release.
The prediction was therefore public about 2 months (protocol) to 3.7 months (mode) before the data existed publicly.

**Line endings.** The pinned hashes refer to CRLF bytes, while the git checkout is LF.
`frozen_inputs/` holds CRLF copies whose hashes equal every pinned value, so all evaluator hash guards
ran unmodified. The content is identical. The author's unmerged branch already documents this
(`cc6f396`, `tests/test_frozen_csv_line_endings.py`).

## 2. Data acquisition and eligibility

The official sources were the GWOSC Event API `allevents` (the same endpoint as the historical
build), the GWOSC v2 catalog index, the GWTC-6.0 release page, and the six Zenodo records it links.
Raw bytes and SHA-256 values are in `data/raw/` and `SHA256SUMS.txt`.

- `gwosc_allevents_raw.json` `d1d5ad8c…`: 772 entries. That is the 671 historical entries
  **unchanged byte-for-byte** (0 revised, 0 removed) plus 101 new GWTC-6.0 entries.
- GWTC-6.0 is the **only** numbered release after GWTC-5.0 in the official index. It satisfies `FIRST_OFFICIAL_CUMULATIVE_LVK_GWTC_RELEASE_AFTER_GWTC_5_0`.
- The cumulative table was built with the **unmodified** `scripts/build_gwtc_table.py` → `data/gwtc6_cumulative_clean.csv` `39c9603c…`.

The original selection was applied with no modification: canonical primary rows, `commonName`
absent from the historical table, p_astro ≥ 0.5, finite positive mass.

| disposition (all 101 GWTC-6.0 rows; per-event list in `results/gwtc6_event_ledger.csv`) | n |
|---|---|
| **INCLUDED**: new, eligible, source-frame chirp mass present | **67** |
| eligible but no source-frame mass (no PE released: 32 with FAR ≥ 1/yr, plus vetoed GW250210_123213). Counted as `n_invalid_mass`, as the protocol prescribes | 33 |
| excluded: GW250207_115645, already in the historical table through `O4_Discovery_Papers` | 1 |

None of the 67 events appear in any training, discovery, validation or holdout set. All 67 lie
inside the V3 training span, and none fall outside the binned V1 support.

## 3. Positive implementation control (GWTC-5, run before touching GWTC-6.0)

| test | committed result | reproduced here |
|---|---|---|
| V1 strict frozen holdout | ΔD = 10.035425, p = 0.00129987 | 10.035425, p = 0.00129987 ✓ |
| V3 unbinned KDE | 2 log LR = 10.012203, 8/10000 | 10.012203, 8/10000 ✓ |
| V4 structured nulls γ = 0 / 1.5 / 2.5 | 9.9501856; 55/1/2 of 10000 | 9.9501856; 55/1/2 ✓ |
| Future-protocol arithmetic (seed 20261014) on the GWTC-5 holdout | (not previously run) | 9.9502, 9/10000, p = 0.00100 |

The supplementary wrapper reproduces the same numbers (`positive_control/`).

## 4. Primary preregistered result (one-shot)

Lock: `results/future_manifest_GWTC-6.0.json` SHA-256 `4804b68a2ec041e3a3745f26d44744e89971f847576f35ecd5863622ff2045fa`,
commit `b28cecf`, pushed to GitHub at **2026-12-18T00:05:39Z** (server-side branch-creation event).
The evaluation followed at 2026-12-18T00:06:00Z (`results/primary_evaluated_at_utc.txt`), and its result was committed unchanged in `a840716`.

| quantity | value |
|---|---|
| genuinely unseen eligible events | 100 eligible; **67 evaluated** (valid mass) |
| observed statistic 2 log LR | **5.5019** |
| null | frozen V3 KDE, 10,000 catalogs of N = 67, seed 20261014 |
| exceedances | 83 / 10000 |
| empirical p | **0.00840**. MC SE 0.00091; 95% Clopper–Pearson interval on the exceedance rate [0.0066, 0.0103] |
| null mean ± sd | −4.91 ± 4.44 (observed is +2.34 sd) |
| threshold / criterion | p < 0.05 and statistic > 0 |
| **evaluator verdict** | **`PASS_FUTURE_FROZEN_MODE`** |

## 5. Supplementary results (cannot override or replace §4)

Items 1–10 were declared in `PRE_EVALUATION_LOCK.md` before evaluation. Items A–D were added after the primary result was known.

**Effect size and phase**

- Statistic per event: 0.082. The expected value under the exact frozen alternative is 0.071, and under the null it is −0.073. The observed effect is 107% of the frozen-model expectation. GWTC-5's was 117%.
- Descriptive refit of (a, b) at fixed k = 9.7 on the 67 new events: phase **1.078 rad** (frozen 1.098, Δφ = **−0.020 rad**) and amplitude 0.417 (frozen 0.385).
  - Bootstrap 68% interval for Δφ: [−0.45, +0.38]; 95%: [−0.98, +0.85].
  - The GWTC-5 holdout refit gave Δφ = +0.36.
  - The refit is never used for the verdict.

**Statistical power** at N = 67, with the critical statistic at 2.40:

| alternative | power | expected statistic |
|---|---|---|
| exact frozen alternative | **0.72** | +4.78 |
| same phase, half amplitude | 0.30 | — |

At N = 104 (GWTC-5) the power was 0.86. A PASS was the likely outcome *if* the frozen model is true. The test was not underpowered.

**Original tests re-applied unchanged**

| test (original seeds) | statistic | exceed. / 10000 | p | verdict |
|---|---|---|---|---|
| V3 frozen KDE mode (k = 9.794) | 6.067 | 79 | 0.0080 | PASS |
| V1 binned polynomial mode (k = 9.602) | ΔD 7.780 | — | 0.0029 | PASS_FIXED_MODE |
| V4 structured null γ = 0 | 5.502 | 315 | **0.0316** | PASS |
| V4 structured null γ = 1.5 | 5.502 | 29 | 0.0030 | PASS |
| V4 structured null γ = 2.5 | 5.502 | 43 | 0.0044 | PASS |
| **V4 overall** | | | worst p 0.0316 | **PASS_ALL_STRUCTURED_NULLS** |

The γ = 0 (no-selection) structured null is the closest to the threshold. Its p was 0.0056 on GWTC-5.

**Measurement uncertainty and posterior-aware checks**

The posterior-aware checks use the official GWTC-6.0 PE samples. All 67 events were range-read from
Zenodo record 24406113, with labels chosen by the rule declared before evaluation: 66 × `C00:IMRPhenomXPHM-SpinTaylor:Bilby` and 1 × `C00:IMRPhenomNSBH:Bilby:multiband`.
PE medians agree with the catalog values to within 1.0%.

| check | result |
|---|---|
| (8) catalog-interval resampling, pre-declared | median statistic 2.26; 48% of draws have p < 0.05 |
| (9) one PE sample per event, pre-declared | median statistic 2.31; median p 0.052; 48% have p < 0.05 |
| **D. calibrated posterior-aware test** (post-lock) | posterior-expected statistic **2.313** vs. its own null −5.66 ± 3.31: **78/10000, p = 0.0079**. Power under the frozen alternative is 0.44. |

Items (8) and (9) were declared before evaluation, but they turned out to be **mis-calibrated by
design**. They add measurement noise to the observed statistic while comparing it with a noise-free
null. Any genuine periodic signal is then attenuated by about exp(−k²σ²/2), so a low pass fraction is
expected whether or not the signal is real. I report them, but they cannot be read as p-values.

Test D fixes this. Each null catalog's events are displaced by that event's own posterior scatter.
It assumes the posteriors translate with their centres in ln M and applies no population or injection
reweighting. Under D the result holds (p = 0.0079).

Posterior attenuation is still large: the posterior-expected statistic is 42% of the point-estimate
statistic on GWTC-6.0. On GWTC-5 it was 81%, from the author's unmerged posterior execution
(8.09 vs 9.95). The evidence is therefore concentrated in fine structure at the scale of the period,
2π/9.7 = 0.648 in ln M, that the posteriors only partly resolve.

**Selection sensitivity and influence**

| check | result |
|---|---|
| BBH-only (mass heuristic, N = 66) | 2 log LR 5.52, p = 0.0117 |
| A. missing-at-null (post-lock): the 33 no-mass events given signal-free KDE values, N = 100 | median p 0.026; 70% of imputations have p < 0.05 |
| B. jackknife (post-lock) | leave-one-out p ranges over [0.0060, 0.0161]. Removing the **5** largest contributors gives p = 0.058. Contributions are capped at +0.67 per event, and 41/67 are positive. |
| C. pooled GWTC-5 holdout + GWTC-6.0, N = 171 (post-lock) | 2 log LR 15.45, p < 1e-4 (0/10000). **Not prospective**, because GWTC-5 was inspected before the freeze. |

**Comparison with GWTC-5**

| | GWTC-5 holdout (V4, not prospective) | GWTC-6.0 (prospective) |
|---|---|---|
| N | 104 | 67 |
| 2 log LR | 9.950 | 5.502 |
| per-event statistic | 0.096 | 0.082 |
| p, KDE null | 0.0009 (V3) / 0.0010 (future arithmetic) | 0.0084 |
| p, V4 γ = 0 / 1.5 / 2.5 | 0.0056 / 0.0002 / 0.0003 | 0.0316 / 0.0030 / 0.0044 |
| refit phase at k = 9.7 | 1.456 | 1.078 (frozen 1.098) |
| power under frozen alternative | 0.86 | 0.72 |

## 6. Interpretation and limits

**What this establishes.** A residual mode was fully specified in August–October 2026: frequency,
amplitude, phase and normalizer, against a training-only KDE. It predicted 67 physically new O4c
mergers better than the frozen baseline, at the preregistered level. Its per-event strength and phase
agree closely with the frozen values, and it passes every original robustness test re-applied unchanged.

**What it does not establish.**

- **No physical mechanism.** It is not evidence for WCT or any other mechanism. The test compares two
  phenomenological densities, and astrophysical structure in the chirp-mass distribution that is
  absent from a KDE trained on O1–O4a data could also favour the tilt.
  - V4 addresses this only for one broken-power-law-plus-peak family with power-law selection.
  - Its weakest scenario (γ = 0) gives p = 0.032.
  - A posterior-aware hierarchical analysis with injection-calibrated selection, using the GWTC-6.0
    sensitivity-estimate releases, has **not** been done.
- **Moderate strength.** p = 0.0084 is a single moderate-significance result. It depends on 5–6
  high-contribution events, and it is substantially attenuated when posterior uncertainty is propagated
  (though it stays significant once that is calibrated).
- **Point estimates.** The prospective result uses catalog point estimates (PE medians), exactly as the
  protocol specified. 33 of the 100 eligible events could not be evaluated because LVK released no
  source-frame mass for them.

## 7. Reproduce

From the repository root, after `pip install -r requirements.txt`:

```bash
cd validation/GWTC6_20261217/frozen_inputs
```
```bash
python ../../../scripts/evaluate_future_gwtc.py evaluate --future-table ../data/gwtc6_cumulative_clean.csv --manifest ../results/future_manifest_GWTC-6.0.json --locked-manifest-sha256 4804b68a2ec041e3a3745f26d44744e89971f847576f35ecd5863622ff2045fa --output /tmp/future_result_repro.json
```
```bash
python ../scripts/gwtc6_supplementary.py --events-json ../results/gwtc6_included_events.json --label GWTC-6.0-new-events --out /tmp/supp_repro.json --posterior-npz ../results/gwtc6_pe_chirp_mass_source.npz --boot 500
```
```bash
python ../scripts/gwtc6_postlock_additions.py
```

To rebuild the inputs (network access to gwosc.org and zenodo.org; no credentials needed):

```bash
curl -fsSL https://gwosc.org/eventapi/json/allevents/ -o allevents.json
```
```bash
python scripts/build_gwtc_table.py --raw allevents.json --out gwtc6_cumulative_clean.csv
```
```bash
python validation/GWTC6_20261217/scripts/extract_pe_chirp_mass.py --record validation/GWTC6_20261217/data/raw/zenodo/record_24406113.json --events-json validation/GWTC6_20261217/results/gwtc6_included_events.json --out pe.npz
```

A later `allevents` download may differ if GWOSC revises entries. The archived bytes in `data/raw/` are authoritative for this run.

## 8. Artifacts

| path | content |
|---|---|
| `PRE_EVALUATION_LOCK.md` | lock record and supplementary plan, committed before evaluation |
| `results/VERDICT.json` | machine-readable verdict |
| `results/future_result_GWTC-6.0.json` | primary one-shot output |
| `results/future_manifest_GWTC-6.0.json` | locked manifest |
| `results/gwtc6_event_ledger.csv` | disposition of all 101 GWTC-6.0 rows |
| `results/supplementary_GWTC-6.0.json` (+ `.primary_null.npy`) | items 1–10 |
| `results/postlock_additions.json` | items A–D |
| `results/gwtc6_pe_chirp_mass_source.npz` (+ `.receipts.json`) | PE chirp-mass samples with label and Zenodo md5 receipts |
| `positive_control/` | GWTC-5 reproductions |
| `frozen_inputs/` | byte-exact pinned inputs |
| `data/raw/` | official snapshots |
| `figures/primary_null_vs_observed.png` | primary null vs observed, GWTC-6.0 and GWTC-5 |
| `SHA256SUMS.txt` | hashes of every file in this directory |

No historical prediction, frozen parameter, protocol or result file outside this directory was modified.
