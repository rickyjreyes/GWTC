# Referee criticism-resolution matrix

The review concerned the illustrated September paper, identifiable by Fig. 2/3 pagination and Eqs. 12–13. Also checked original August and new December publications. Verdicts adjudicate objections, not intentions.

| Reviewer objection | Assessment | Evidence / correction | Status |
|---|---|---|---|
| Earlier document linked | Valid practical concern | Original 22118639, illustrated 22256802, new 25506439 retrieved; version-specific DOI links in README. | Resolved |
| What happened to significant figures; why the sig figs? | Valid | Finite grid maxima and stored solver digits are not physical precision; 9.7 is an empirical rounded point. | Clarified; coverage open |
| Where does k_pred (12) come from? | Original did explain later, unclear cross-reference | Original Eq. 84 mean 9.6982216; V2/V3 grid maxima 9.6023256 and 9.7941176. First paper after GWTC-5 scoring, not theory-derived. | Resolved |
| Where does range (13) come from? | Valid | Both grid winners enclosed; 9.5–10.0 fixed in V4 script lines 32–33. No contemporaneous coverage or endpoint derivation found; midpoint 9.75. Prospective score uses fixed k only. | Partial |
| Missing parameter-space contours | Valid | New conditional contours for three cohorts, full coarse and local profile CSV, conditional bootstrap. No claim of calibrated confidence regions. | Partial |
| Show binning problem | Valid communication issue | May historical table B20 k=32.697, B30/40/50 k=4.483; October Nyquist issue #15. New training-only 60 settings across origins, widths and degrees. | Diagnostic resolved |
| New protocol not subject to binning | V3 mathematically unbinned; smoothing dependence remains | Independent unbinned score/profile. Changing bandwidth moves best frequency from 17.64 to 9.69 to 4.2–4.7. | Partial |
| Robustness to binning and more | Legitimate | Full sweeps, flexible mixture and spline challenge show dependence. | Concern confirmed |
| No proposed model or justification/comparison | Partly valid: S5/S6 contain models, but weak explanations/alternatives | Explicit equations and normalization; V4 three structured scenarios. New GMM and spline tests show ordinary flexible density can outperform. | Major concern confirmed; physical alternatives open |
| Unclear V2, V3 etc. | Valid | V1 strict protocol plus V2 polynomial, V3 KDE robustness, V4 fixed k structured nulls, GWTC6 future protocol. | Resolved |
| Statistical tools and analysis unexplained | Partly valid | Equations, MC rank test, conditional vs hierarchical scope; archived evaluators and independent numerical implementation. | Partial |
| Data exploration / incomplete S12.2 selection effects | Valid | 671/772 raw rows reconstructed, analysis counts 173/104/67, 33 future masses missing, official injection documentation read. No full PE/injection analysis. | OPEN |
| Improper error analysis | Valid concern; no evidence of author's personal comprehension | CP intervals, descriptive phase bootstrap, PE expectation, conditional-frequency uncertainty. Full coverage and source/detector covariance open. | Partial |
| Fig 2 does not look like several hundred data points | Misinterpretation induced by presentation | scripts/make_publication_figures.py lines 74–90: frozen bin probabilities. 173 training masses, 40 bins, new raw counts overlay. | Resolved |
| Fig 3 asymmetric error range | Valid clarity issue | Script lines 93–116: shaded nominal band, dashed 9.7, V3 optimum 9.7941. Not a confidence interval. | Partial |
| Dashed line vs V3 training maximum | Valid | Mean-rounded prediction vs one discrete grid optimum. | Resolved |
| Weird equally spaced bins | Need distinguish figures | Fig 2 equal log-mass bins; Fig 3 evenly spaced k grid, not histograms. | Clarified |
| No textual figure references | Valid for illustrated PDF: numbered mentions occur only in captions | December PDF references several but not all. New manuscript explains each included figure. Current generators ran separately; not pixel-perfect old editions. | Partial |
| Hashes provide no scientific benefit | Incorrect as blanket claim; chronology caveat legitimate | Verify exact artifact identity, guards against alteration. Raw SHA and GWTC7 manifest verified. V1 frozen model publicly committed AFTER result; no proof of prior private freeze. V3/V4 commits precede results; October protocol predates December release. | Partial |
| More interested in IP than science | Speculation | Hashes establish integrity, not IP protection or author motives. | No scientific objection |
| S17 falsification criteria poorly constructed | Partly valid | Nonrejection, failed prediction, effect-size contradiction and theory falsification distinguished. New proposed operational criteria; frozen criteria untouched. | Conceptual correction |
| Comparable strength under arbitrary transforms | Valid objection | Invertible coordinate transform and Jacobian cancel likelihood ratio, verified for mass, log10 mass and squared mass. Fresh cosine in transformed coordinates is different model; delete criterion. | Resolved |
| Arbitrary coordinate/model unclear | Valid clarity issue, but original models stated | Explicit density, phase conventions and Jacobians in manuscript. | Resolved conceptually |
| Who wrote Python? LLM generated? | Provenance disclosure legitimate, not validity judgment | Compound-posterior scanner first tracked 5d6eda0, commit author alone not exact code provenance. Later a37c2eb explicitly AI co-authored. Audit AI-assisted; 163 tests and independent score verification. | Legacy provenance open |
| Divisibility by 500 in null loop | Misunderstanding of logging; substantive residual null concern valid | gwtc4_wct_catalog_scan_compound_posterior.py:402–441. Fit polynomial, permute fitted residuals, rescan k save max Delta chi². Modulo 500 prints progress only. Synthetic false-positive/power checks demonstrate nonexchangeability risk. | Logging resolved; legacy calibration open |
| What produced VERDICT.json? | Valid | Only tracked path validation/GWTC6_20261217/results/VERDICT.json added a37c2eb. Full-history filename search and tracked source grep find no generator. Evaluator line 123 generates underlying machine verdict, not narrative wrapper. verify_receipts.py regenerates numerical fields, not chronology prose. | Historical generator unknown |

## Historical timeline (Git dates, not proof of blindness)

- 5d6eda0 May 25: initial legacy code. 45a508f May 29: cumulative 277-event exploration includes GWTC5.
- 1067a5f August 26: earlier baseline CV/manifest; 86b8283 and 2846f0f correct canonical split and training selection. 91d6c13 documents strict sequence.
- b69842e 21:19:01 UTC August 26: result committed. ade4043 21:19:39: historical V1 frozen model artifact committed afterward.
- 527f57a 21:31:15 UTC: V3 frozen model commit. 0909b98 21:32:23 result.
- Zenodo 22118639 created 22:32:36 UTC; midpoint and band after GWTC5 result.
- a4dd49d 22:56:25 UTC: V4 frozen. 8264a95 22:58:20 result.
- 764c0bc October 14: future protocol, merged in PR #17; before December release.
- b28cecf1 December 18 00:05:38 UTC: lock GWTC6 event manifest. a840716c 00:06:10: primary result. a37c2eb 00:26:33: supplementary report and narrative verdict. Lock discloses one inspected mass/schema inspection, no parameter tuning permitted.
- cbbb26c December 20: GWTC7 registered; manifest verified. No modification.
- 9b6581e December 21: audited main. New separate paper.

## Historical loop

At each frequency weighted least squares adds sine/cosine to the polynomial and calculates reduction in weighted residual sum of squares. Null holds fitted polynomial, permutes residuals, refits/rescans and records max over frequencies. This addresses frequency multiplicity within that resampling scheme, not the complete model-selection process or correlated/heteroskedastic residuals. Synthetic simulations at 300 outer trials per scenario demonstrate failure under nonexchangeability; they are not a calibration of the actual historical GWTC measurement errors. Divisibility by 500 merely logs the progress counter. The distinct unbinned GWTC6 reference samples iid events from fixed KDE, not this residual permutation.

## Open gates

The exhaustive 20-section request remains incomplete: joint PE/injection weighting, full fit-selection simulation, physical competing populations, coverage and actual legacy scan data reproduction need additional work. Current evidence supports reproducible model-conditional prediction and substantial alternative model challenge. No new sigma claim.
