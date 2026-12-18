# GWTC-6.0 validation — pre-evaluation lock record

Written and committed **before** the GWTC-6.0 residual statistic was computed.
No residual, likelihood ratio, frequency fit or p-value on GWTC-6.0 events had
been computed when this file and `results/future_manifest_GWTC-6.0.json` were
committed. The commit is pushed to GitHub so its server-side push time serves as
the independent timestamp the protocol requires (`docs/FUTURE_REPLICATION.md`).

## Locked manifest

| item | value |
|---|---|
| protocol | `protocols/future_gwtc_v1.json` (commit `764c0bc`, merged in PR #17 at 2026-10-14T23:33:26Z), SHA-256 `9bc5c9791a5fe2b5ecabe778972b3d90331375017432a7331409f407cf054ddc` |
| release | GWTC-6.0 (O4c), DOI 10.7935/mfe7-gm11; first numbered GWTC release after GWTC-5.0 in the official GWOSC catalog index |
| future table | `data/gwtc6_cumulative_clean.csv` (built by the **unmodified** `scripts/build_gwtc_table.py`), SHA-256 `39c9603c5df14076f6b3a9c74400c217663e685c5706f77fcd1d4713a5bbed71` |
| manifest | `results/future_manifest_GWTC-6.0.json`, SHA-256 **`4804b68a2ec041e3a3745f26d44744e89971f847576f35ecd5863622ff2045fa`** |
| eligible new events | 100 (all GWTC-6.0, all p_astro ≥ 0.5); 67 with finite positive source-frame chirp mass; 33 without (no PE: FAR ≥ 1/yr, or vetoed) |
| excluded | 1: GW250207_115645, already in the historical table through `O4_Discovery_Papers` |

## Primary test (unchanged from the protocol)

```
cd validation/GWTC6_20261217/frozen_inputs
python ../../../scripts/evaluate_future_gwtc.py evaluate \
  --future-table ../data/gwtc6_cumulative_clean.csv \
  --manifest ../results/future_manifest_GWTC-6.0.json \
  --locked-manifest-sha256 4804b68a2ec041e3a3745f26d44744e89971f847576f35ecd5863622ff2045fa \
  --output ../results/future_result_GWTC-6.0.json
```

The statistic is the V4 frozen mode (k = 9.7, a = 0.17539820818119706, b = 0.34311596388867205,
Z = 1.051624662201406) against the frozen V3 training KDE, with 10,000 fixed-model null catalogs
and seed 20261014. PASS requires a positive statistic and p < 0.05. Otherwise the result is FAIL.

## Supplementary analyses, declared before evaluation (cannot override the primary)

`scripts/gwtc6_supplementary.py` (SHA-256 `f45b1c8f52cb37b143397f1a077aa04cfe5668dd534e01c29e760d9f522faddd`)
runs these on the same 67 events:

1. Primary statistic recomputed independently, with Monte Carlo SE and a Clopper–Pearson interval.
2. The original V3 frozen KDE mode (k = 9.794), original seed 314159.
3. The original V1 binned polynomial frozen mode (k = 9.602), original seed 271828.
4. The original V4 structured non-periodic population nulls (γ = 0, 1.5, 2.5), original seeds, 10,000 each.
5. Power at N = 67 when the alternative is the frozen model itself, and at half amplitude.
6. Effect size: the statistic per event against its expectation under the null and under the frozen alternative.
7. Phase agreement, descriptive only: refit (a, b) at fixed k = 9.7 on the new events, with a bootstrap.
8. Measurement uncertainty: split-normal resampling of the catalog 90% intervals, 2000 realizations.
9. Posterior-aware: one official PE sample per event per realization, 2000 realizations.
   For each event, the analysis label is chosen in this order: `C00:Mixed`, else the first
   `C00:*` label, else the first label present. The dataset field is `chirp_mass_source`.
   No population reweighting is applied.
10. Selection subsets: inside the V3 training span, and BBH-only (mass heuristic).

The same script was run first on the GWTC-5 holdout as an implementation control
(`positive_control/gwtc5_supplementary_control.json`). It reproduced V1 p = 0.00129987,
V3 8/10000 and V4 55/1/2 of 10000 exactly.

## Disclosures

- While inspecting the schema I printed the full record of one GWTC-6.0 entry,
  GW251117_213833 (chirp mass 29.3 M☉), and the counts above. No other mass values
  were examined, and no statistic was computed. Nothing in the protocol can be tuned
  in any case: k, amplitude, phase, Z, KDE, selection, null and threshold are all pinned.
- The protocol pins SHA-256 values of the frozen inputs as they were stored with CRLF
  line endings. The repository checkout stores them with LF. `frozen_inputs/` holds
  byte-exact CRLF copies whose hashes equal the pinned values: clean table `2e856c7f…`,
  manifest `90e3ae25…`, V3 `978fe482…`, V4 `69448001…`. The content is identical,
  and the evaluator's hash guards run unmodified.
- "Published" date 2026-12-16 is when the Zenodo GWTC-6.0 records were created.
  The GWOSC release date is not exposed by the API. A repository index check on
  2026-10-15 (`docs/FUTURE_REPLICATION.md`) found no post-5.0 release.
