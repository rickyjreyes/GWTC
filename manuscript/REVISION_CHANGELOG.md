# GWTC-7 prediction paper: December 21, 2026

New, separate paper: **A 1.911-Fold Log-Periodic Recurrence in Gravitational-Wave Chirp Masses: Prospective Validation in GWTC-6 and a Frozen GWTC-7 Prediction** (27 pages), in [`gwtc7/`](gwtc7/) with its [PDF](gwtc7/GWTC_Prediction_with_Figures.pdf), [LaTeX source](gwtc7/GWTC_Prediction_with_Figures.tex), 11 figures, Zenodo-ready zip and [SHA-256 checksums](gwtc7/SHA256SUMS). It does not replace the August 26 and September 2 Zenodo papers. The source in this directory is left unchanged as the earlier record. No frozen input, statistic, endpoint or eligibility rule changed; registration commit `cbbb26c` is untouched.

# Release history: December 21, 2026

December 20 preparation notes for the December 21, 2026 release. Author: Richard J. Reyes. The new release title is Log-Periodic Structure in the GWTC Chirp-Mass Distribution: Prospective Validation and a Frozen GWTC-7 Prediction. PDF synchronization with the new title and date is pending; historical build notes below refer to earlier source states.

- Adapted the author's editable LaTeX illustrated manuscript, preserving its original V2/V3 methods, results and historical provenance. Replaced obsolete future-test plans with the completed V4 GWTC-6 test, later numerical calibration, retrospective cumulative result, and registered GWTC-7 protocol and forecasts.
- Updated abstract, data chronology, interpretation, limitations, conclusion and bibliography. Corrected historical-blindness language and the Li/Huggins bibliographic attribution. Added the explicit WCT motivation citation.
- Retained five historical figures as vector PDF exports of the existing `figures/publication/*.svg` files, plus the archived GWTC-6 primary figure. Removed the superseded original evidence-summary figure from the manuscript rather than modifying its scientific content.
- Identified the 33 missing-mass events, uncertain phase fit, event influence, and the scope of the posterior resampling diagnostics. No new scientific results, simulations, refits, future data or recalibrations.
- Main at review: `b3238ec7bd95afa8284ec9693112dddb666af000`. [Registration PR 26](https://github.com/rickyjreyes/GWTC/pull/26) merged. [Custody PR 32](https://github.com/rickyjreyes/GWTC/pull/32) open/unmerged at review. The manuscript does not assert an independent custodian has agreed.

## WCT equation provenance clarification

- The abstract, introduction, conclusion and new theoretical-origin section explicitly attribute the log-periodic functional hypothesis to the author's earlier WCT spectral work.
- Cited the original JUNO equations (10)-(11), LHCb coordinate map (9)-(13), open-data collider winding (21)-(22), and NIST exponential-link and winding equations (13), (19). All four local source PDFs match the official Zenodo file MD5s.
- Showed the existing GWTC exponential density and score as the normalized statistical adaptation of the antecedent harmonic; documented the empirical calibration of frequency and phase.
- Made the plus/minus phase conventions explicit. No frozen numerical parameter, statistic, code, endpoint, or input changed. No scientific computations performed.

## Original publication record

Original manuscript dated August 26, 2026. Zenodo [original record](https://doi.org/10.5281/zenodo.22118639) lists August 27, 2026; the [illustrated version](https://doi.org/10.5281/zenodo.22256802) states September 2, 2026 update on its title page and preserves the August 26 original date. Both are versions under concept DOI 10.5281/zenodo.22118638. Both original PDFs were downloaded and matched their Zenodo file MD5s (no changes).

| Original file | MD5 | SHA-256 |
|---|---|---|
| GWTC_Prediction.pdf | 7c8572cae27572de92d53c38ea2c34cc | f07ef31a2863c306cc71802f7bbe209264ab3046b654bd4d48e2f6d9919d78d9 |
| GWTC_Prediction_with_Figures.pdf | 50c6d8a69f3c009535c0ec2d2e5eb082 | 72ec33bb8e5afc5593415a05682d9fa5e7071d11a352d3499d063b4b5bab9e0c |

## Build

From the repository root:

```sh
cd manuscript
pdflatex -interaction=nonstopmode -halt-on-error GWTC_Prediction_with_Figures.tex
pdflatex -interaction=nonstopmode -halt-on-error GWTC_Prediction_with_Figures.tex
```

The usual TeX Live LaTeX distribution with AMS, geometry, graphics, hyperref, xurl, seqsplit, microtype and enumitem packages suffices. The included figure PDFs are format conversions only; the GWTC-6 image is referenced from the existing validation directory. The PDF was actually compiled twice in TeX Live pdfTeX 1.40.26 using a locally initialized LaTeX format and AMS font map due to the execution environment's missing format cache. No unresolved references, overfull boxes or compilation errors in the final log. The compiled PDF was rendered and reviewed for layout. The PDF can be uploaded to Zenodo after author approval; source is included for journal typesetting.

Scientific regression tests were intentionally not run under the no-new-calibration/no-simulation instruction. The PR changes only `manuscript/` so the repository's existing paths-filtered scientific CI does not trigger. The 21 registered inputs and pinned manifest passed separate byte-level verification (see claim verification).

## December 21, 2026: publication figures

Added six scientific redraws of the supplied illustrations, with the original
WebP files preserved byte-for-byte in `figures/outreach/`. Four redraws appear
in the main paper and two in Appendix A. The existing cross-method frequency
figure was removed from the layout because the values are retained in the
text and table. The source asset remains in the repository.

| Main / supplement | Figure | Content |
|---|---|---|
| Main | 1 | Linear-to-log mass coordinate warp and density ratio |
| Main | 7 | Posterior curtain from all 67 GWTC-6 event posteriors |
| Main | 8 | Three fixed-frequency coefficient likelihood landscapes |
| Main | 9 | 344-event score accumulation and calibrated reference values |
| Supplement | 10 | Log-mass helix and phase projection |
| Supplement | 11 | Registered GWTC-7 hypothetical power scenarios |

The six new PDFs are generated from archived inputs with
`python manuscript/render_scientific_figures.py` from the repository root.
The supplied originals, the deterministic renderer and the provenance
receipt are retained together. The renderer requires the repository's
existing NumPy, SciPy, pandas and Matplotlib dependencies. The contour
panels use top-down likelihood views for legibility in print.
No new frequency selection, parameter fit, Monte Carlo simulation,
catalog retrieval or primary test is performed. The display-only smoothing,
likelihood grids and rounded-convolution plots do not enter any registered
decision. See `CLAIM_VERIFICATION.md` for underlying numerical sources.

Only files under `manuscript/` were changed; the 21 registered file hashes
and the manifest match both the original registration and current main.
The final PDF was compiled twice and its 26 pages reviewed visually.
The December 20 build notes above describe the previous revision.
