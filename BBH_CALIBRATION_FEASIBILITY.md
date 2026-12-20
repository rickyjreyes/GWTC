# BBH-only hierarchical calibration feasibility

**PARTIALLY FEASIBLE · 2026-12-20 · Retrospective audit**

A BBH restriction resolves the two observed zero-support problems in [archived PR 31](https://github.com/rickyjreyes/GWTC/commit/0441fd75d16903a0ff13d639ae6d7fe8d77a1fb6). Conditional event integrals and a search-threshold selection estimate are possible. **No calibrated hierarchical p-value or significance is available.** The public products checked do not reproduce the joint measurement and publication process. The gate stopped execution before training, scoring, deletion tests or null trials.

## Eligibility ledger

Intersect each original event set with the [LVK cumulative BBH-only list](https://doi.org/10.5281/zenodo.25102420) by unique event name. Preserve historical deduplication. [LVK §§2.1–2.3](https://arxiv.org/abs/2612.23189) require a false-alarm rate (FAR) below 0.25 per year in at least one search to limit noise contamination. Adopt the published roster directly. No modulation, mass estimate or event score enters this decision.

| Original sample | Original | Search BBH majority alone | LVK BBH intersection | Excluded |
|---|---:|---:|---:|---:|
| GWTC-5 | 104 | 104 | 94 | 10 |
| GWTC-6 | 67 | 66 | 60 | 7 |
| Total | 171 | 170 | 154 | 17 |

The majority column checks released search probability p_BBH > 0.5 separately. It is a diagnostic, not an additional LVK cut. Within the two run windows the unrounded search FAR reproduces both LVK lists (BBH and full spectrum) exactly, 94 and 61 IDs. GW250207_115645 was already in the [pre-test snapshot](validation/GWTC6_20261217/frozen_inputs/tables/gwtc_events_clean.csv) as an O4 discovery. It never belonged to the 67. GW240824_205609 stays in at 0.246221/yr despite rounded display.

**All exclusions** fail FAR. Values below are per year, rounded after selection. Only the starred event also lacks BBH majority. The [171-row ledger](research/bbh/eligibility.csv) records probabilities, waveform labels and support counts.

| GWTC-5 | FAR | GWTC-6 | FAR |
|---|---:|---|---:|
| GW240525_031210 | 0.288806 | GW250202_184902 | 0.390010 |
| GW240531_040326 | 0.868907 | GW250206_212530* | 2.687183 |
| GW240612_081540 | 0.559673 | GW250208_112702 | 0.638325 |
| GW240908_125134 | 0.290245 | GW250304_014131 | 0.399569 |
| GW241009_022835 | 0.973994 | GW250304_062245 | 0.773322 |
| GW241124_024914 | 0.782695 | GW250327_015331 | 0.334936 |
| GW241201_055758 | 0.829843 | GW250717_090104 | 0.441050 |
| GW241210_120900 | 0.284536 | | |
| GW241230_233618 | 0.476259 | | |
| GW250109_074552 | 0.417141 | | |

GW250206_212530 has search probabilities BBH 0, BNS 0.593 and NSBH 0.157. Its archived NSBH analysis has 15,193 aligned-spin draws, with maximum secondary mass 2.247 solar masses. The waveform label alone cannot determine the physical subclass. The [vetoed GW250210_123213](https://gwosc.org/GWTC-6.0/) also fails FAR and was never in the 67.

## Feasibility checks

| Requirement | Finding |
|---|---|
| Mass overlap | **Resolved for observed draws.** Every retained event has at least 10,696 draws inside a conservative common region of the [three models](research/hierarchy/model.py), secondary ≥4 and primary ≤90 solar masses. All 170 majority candidates also have overlap. |
| Spin orientation | **Resolved for archived labels.** All 2,533,264 retained draws are off-axis under isotropic precessing priors with magnitudes uniform to 0.99. No aligned-only label remains. An arbitrary astrophysical spin law still requires matching event and injection weights. |
| Sampling priors | **Partial.** Archived mass, spin and inferred distance range violations total zero. GW240925_005809 lacks separate component constraints. Finite prior truncation, reference frequencies and cosmology consistency remain to be validated. All 154 archived IMRPhenomXPHM-SpinTaylor labels differ from LVK's population choices (81 NRSur7dq4, 73 SEOBNRv5PHM). Their waveform families are present in PE summaries. Their prior audits cannot be inherited. |
| Injection reweighting | **Partial.** Source mass, redshift, spin proposal and time-weight fields permit importance sampling. A target-specific support, effective sample size and integration error check is still required. |
| PyCBC | **Unresolved for exact catalog replay.** All four searches provide FAR. Only three expose astrophysical probabilities. The FAR-only calculation bypasses this gap. It cannot establish the probability of satisfying the original catalog criteria. |
| Selection and publication | **Observed IDs resolved, normalization partial.** Agreement on recorded events cannot establish the probability of a new source surviving classification, vetoes, contamination, PE availability and publication. A validated selection model or evidence that the extra conditions are redundant is missing. |
| Measurement response | **Unresolved and decisive.** Neither the inspected O4 campaign nor the cumulative release specification supplies paired recovered-injection posteriors. Real-event posteriors condition on observed data. Calibration requires repeated measurements through the same search, publication and PE procedure, or an independently validated equivalent with coverage checks. |

Some draws receive zero model weight. Three events have 52 draws with secondary ≤3, including four ≤2.5 in GW241109_115924. Of the retained events, 37 have draws above the spline primary limit of 90 (29,117 draws), including 21 above the common cap of 120 (4,745 draws). These tails warrant model checks. They do not justify additional exclusions.

The [O4 injection screen](research/bbh/injections.json) inspected 4,404,136 stored rows and 119 fields. The last column counts rows with only PyCBC passing FAR and no visible search probability ≥0.5. These are **unweighted diagnostics**, not missed-event estimates or efficiencies.

| Run | FAR passes | Positive isotropic spin ratio among passes | PyCBC-only ambiguous |
|---|---:|---:|---:|
| O4b | 467,388 | 464,944 | 9,406 |
| O4c | 380,401 | 378,536 | 6,506 |

## Interpretation and decision before January 10, 2027

[Archived evidence](research/hierarchy/HIERARCHICAL_NULL_CALIBRATION.md) remains unchanged. GWTC-6 prospective KDE gave 2.39σ originally and 2.344σ with refined calibration of the same test. The 171-event KDE result is nominally 3.955σ, retrospective and unadjusted for historical selection. The original 67-event PL + Peak, two-peak and spline **twice log likelihood ratios** were 1.7845, 5.0379 and 3.8701. All three BBH comparisons remain **INCOMPLETE**. Predictive improvement on the subset is unknown.

Keep the [primary protocol](validation/GWTC7/PROTOCOL.md) unchanged. The frozen tilt is exp[0.38534801946867075 cos(9.7 ln(Mc/M☉) − 1.0982350914698238)] for source-frame chirp mass. All 21 registered hashes and the training lock passed. No future observations were used. A separate prospective intersection could be fixed in advance using the first corresponding official BBH roster, the same threshold and prior-ID exclusions, with no result if the release is incompatible. **Defer a supplement and simulations** pending the missing response and selection validation.

## Provenance and reproduction

[Input manifest](research/bbh/inputs.json) pins the LVK rosters, search and PE summaries and sensitivity documentation by URL, release MD5 and SHA-256. [PR 31 provenance](research/hierarchy/provenance.json) covers PE and injections. Rechecked decoded columns, spins and analytic priors for 171 events. Range reads do not verify whole PE files. Verified full [O4 file](https://doi.org/10.5281/zenodo.22286580) SHA-256 and reviewed the [cumulative specification](https://doi.org/10.5281/zenodo.22286569) used by LVK. See [Essick et al.](https://doi.org/10.1103/44x3-hv3y).

From the repository root use the external PE cache and O4 HDF described in [acquisition instructions](research/hierarchy/REPRODUCE_CALIBRATION.md). Omit the PE option for a roster-only check.

```bash
sha256sum -c research/hierarchy/CALIBRATION_SHA256SUMS.txt
python research/bbh/eligibility.py "$CACHE/tables" --download --pe "$CACHE/pe" > /tmp/bbh.csv
diff -u research/bbh/eligibility.csv /tmp/bbh.csv
python research/bbh/injection_screen.py "$CACHE/obs.hdf" > /tmp/bbh.json
diff -u research/bbh/injections.json /tmp/bbh.json
```
