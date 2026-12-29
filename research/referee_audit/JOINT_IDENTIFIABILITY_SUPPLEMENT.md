# Mathematical supplement: joint uncertainty and identifiability (retrospective, conditional)

**Scope:** Extends the existing [PR #41](https://github.com/rickyjreyes/GWTC/pull/41) mathematical audit, not the registered experiment. No new observational data, GWTC-7 inputs, event-PE samples, injection campaigns, frozen parameters or historical scores were accessed. This document **does not establish uniform population-level coverage**.

## 1. Joint score and Fisher information for the existing model

For dimensionless log source-frame chirp mass \(x=\log(M_c/M_\odot)\), write the existing conditional detected-event model as

\[
p(x\mid a,b,k,q_0)=\frac{q_0(x)\exp[a\cos(kx)+b\sin(kx)]}{Z(a,b,k)},\quad
Z=\int q_0(t)\exp[a\cos(kt)+b\sin(kt)]\,dt.
\]

Here \(q_0\) is the fixed archived detected-event KDE and is normalized over the support of the original analysis. Put \(c=\cos(kx)\), \(s=\sin(kx)\), and \(h=-a x\sin(kx)+b x\cos(kx)\). The one-observation joint score is

\[
S_{(a,b,k)}(x)=(c,s,h)-\mathbb E_p(c,s,h).
\]

Consequently the conditional Fisher information for \(n\) independent detected observations is
\[
I_{(a,b,k)}=n\,\operatorname{Cov}_p(c,s,h).
\]
This identity follows by differentiating the log partition function. It is a model-specific information identity, **not** a claim that the true astrophysical catalog is iid from \(p\).

If \(a=b=0\), then \(h\equiv0\) and the frequency row and column vanish. Thus **frequency is non-identifiable under zero harmonic amplitude**. Ordinary 3-dimensional Gaussian/Wilks uncertainty for \((a,b,k)\) cannot be presumed near that boundary. At weak amplitude, the \(k\) curvature may become arbitrarily small and its marginal confidence set may be disconnected.

For \(A=\sqrt{a^2+b^2}>0\), the phase convention \(a\cos(kx)+b\sin(kx)=A\cos(kx+\phi)\) gives
\[
\phi=\operatorname{atan2}(-b,a),\quad
\nabla_{(a,b)}\phi=\frac{(b,-a)}{a^2+b^2}.
\]
The delta-method phase variance \(\nabla\phi^\top\Sigma_{ab}\nabla\phi\) is only a **local approximation** and degenerates as \(A\to0\). Use circular intervals or joint Cartesian \((a,b)\) regions when amplitude is weak.

## 2. Exact confidence-set transformation to recurrence ratio

For \(k>0\), \(\lambda(k)=\exp(2\pi/k)\) is strictly decreasing, with derivative \(d\lambda/dk=-2\pi\lambda/k^2\). A valid confidence set \(C_k\) maps exactly to \(\lambda(C_k)\), preserving its **actual** coverage under this one-to-one transformation. A nonuniform, conditional or poorly calibrated interval does not become uniformly valid by transformation.

Applying this identity to the **existing conditional local-grid regions** in `FREQUENCY_CALIBRATION.md` (descriptive, not prospective acceptance windows):

| Sample | Reported conditional local-grid k region | Corresponding ratio region (rounded) |
| --- | --- | --- |
| Historical training | [8.85, 10.65] | [1.8039, 2.0339] |
| GWTC-5 | [8.45, 11.55] | [1.7229, 2.1034] |
| GWTC-6 | [7.00, 7.50] U [9.50, 11.95] | [2.3112, 2.4537] U [1.6918, 1.9375] |

Frozen \(k=9.7\) maps to \(\lambda=1.9112377381\). The second GWTC-6 component includes it, but the first component and its boundary at \(k=7\) cannot be discarded. The reported profile regions are conditional on the fixed KDE, restricted \(k\) grid and the two generating scenarios used for coverage calibration.

## 3. What remains unverified

The full scientific population likelihood must incorporate latent source parameters \(\vartheta\) (including mass ratio, redshift and spins where relevant), event data \(d_i\), event posterior sampling priors and detection efficiency:
\[
\mathcal L(\Lambda)\propto\prod_{i=1}^N
\frac{\int p(d_i\mid\vartheta)\,\pi(\vartheta\mid\Lambda)\,d\vartheta}
{\alpha(\Lambda)},\qquad
\alpha(\Lambda)=\int p_{\rm det}(\vartheta)\pi(\vartheta\mid\Lambda)\,d\vartheta,
\]
conditional on the number of detected events and under the assumed selection model. This schematic form is **not** yet a fitted or verified catalog likelihood; event evidences, posterior-prior weights and injection selection estimates require consistent measures, error controls and eligibility.

**Outstanding empirical/calibration gates:** (1) joint amplitude/phase/frequency profiling with nuisance and training-density refits; (2) conditional versus unconditional coverage over a sufficiently specified population family; (3) source-frame PE posterior uncertainty and injection selection; (4) near-zero-amplitude/non-identification calibration; (5) material alternative-population comparisons. No new p-values, sigma values or inferred astrophysical population regions are asserted here.

**Preservation:** GWTC V1/V3/V4, GWTC-5/6, all GWTC-7 frozen artifacts and their acceptance criteria are unchanged. The new `joint_information_check.py` independently checks the identities using synthetic probability vectors only.
