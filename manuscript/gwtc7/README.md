# A 1.911-Fold Log-Periodic Recurrence in Gravitational-Wave Chirp Masses: Prospective Validation in GWTC-6 and a Frozen GWTC-7 Prediction

Richard J. Reyes · GWTC-7 prediction paper · December 21, 2026 · 27 pages

This is a separate paper. It does not replace the earlier Zenodo papers
(original manuscript, August 26, 2026, doi:10.5281/zenodo.22118639;
illustrated version, September 2, 2026, doi:10.5281/zenodo.22256802),
nor the earlier source in [`manuscript/`](../), which is kept unchanged.

## Files

| File | Link |
|---|---|
| Compiled PDF | [GWTC_Prediction_with_Figures.pdf](https://github.com/rickyjreyes/GWTC/blob/main/manuscript/gwtc7/GWTC_Prediction_with_Figures.pdf) |
| LaTeX source | [GWTC_Prediction_with_Figures.tex](https://github.com/rickyjreyes/GWTC/blob/main/manuscript/gwtc7/GWTC_Prediction_with_Figures.tex) |
| Figures (11) | [figures/](https://github.com/rickyjreyes/GWTC/blob/main/manuscript/gwtc7/figures) |
| Zenodo-ready source package | [GWTC7_Mass_Ladder_source.zip](https://github.com/rickyjreyes/GWTC/raw/main/manuscript/gwtc7/GWTC7_Mass_Ladder_source.zip) |
| SHA-256 checksums | [SHA256SUMS](https://github.com/rickyjreyes/GWTC/blob/main/manuscript/gwtc7/SHA256SUMS) |

The GWTC-7 prediction itself is registered in commit `cbbb26c` and
[`validation/GWTC7/`](../../validation/GWTC7/); this paper changes none
of its 21 frozen inputs.

## Build

```bash
pdflatex GWTC_Prediction_with_Figures.tex
pdflatex GWTC_Prediction_with_Figures.tex
```

Run from this directory (or from the extracted zip folder) so that
`figures/` is found. The second run resolves cross-references.
Compiling inside a zip viewer without extracting will fail to find the
figures. Requires a standard TeX Live or MiKTeX installation
(packages: amsmath, amssymb, bm, booktabs, longtable, graphicx, xcolor,
hyperref, xurl, seqsplit, microtype, enumitem).

## Figure provenance

All 11 figures are byte-identical copies of existing repository files:
ten from `manuscript/figures/` and `primary_null_vs_observed.png`
from `validation/GWTC6_20261217/figures/` (original PNG). The figure
scripts and data remain at those original locations.
