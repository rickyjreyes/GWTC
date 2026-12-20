# Stage II | Rigid rotation and transfer to a second catalog

Richard J. Reyes, [WCT](https://doi.org/10.5281/zenodo.15644222) and [GWTC](https://doi.org/10.5281/zenodo.22256802). Follow-up to [PR 28](https://github.com/rickyjreyes/GWTC/pull/28) and [issue 27](https://github.com/rickyjreyes/GWTC/issues/27). Verdict PHYSICAL_PREMISE_UNRESOLVED. No target-free frequency, ratio or absolute phase. The following restrictions are new relative to the static argument in [stage I](../README.md). They concern the corrected S004 rail only.

## 1. Exact moving frame

Use the action, measure, sign convention and boundary form in stage I and [upstream quadratic expansion](https://github.com/rickyjreyes/geometry_of_resonance/blob/9c7664f/docs/cross_paper/QUADRATIC_ACTION_AND_DISPERSION.md). Write ψ=a exp(iφ) on a nonzero patch. For either P=Δ or Q=Δ−∂τ² use its associated metric contraction and put

    X_L = La − a (∂φ·∂φ)_L
    Y_L = 2(∂a·∂φ)_L + a Lφ
    Z_L = X_L + iY_L
    Lφop h = Lh + 2i(∂φ·∂h)_L + (iLφ−(∂φ·∂φ)_L)h.

The real equation is Re E=0 and the angular equation is a Im E=0, where

    E = −Z_Q + a(F' H−V') + Qφop U + Pφop Y
    U=F(κZ_Q+γZ_P/2), Y=F(θZ_P+γZ_Q/2)
    H=κ|Z_Q|²+θ|Z_P|²+γ Re(Z_Q conjugate(Z_P)).

Here u=a² and F=u/(u+ε² exp(−2αu))². No products have been commuted through operators. P is the metric Laplacian, including the Jacobian on curved spatial coordinates in flat space. For a circular tube of major radius B use scale factors (1,r,B+r cos θ), with r<B. That last factor breaks radial dilation unless B is transformed too. At zeros work in Cartesian field variables. With the original density expressed as Lagrangian ℒ(a,∂a,∂²a,∂φ,∂²φ), the angular equation is divergence of J^μ=∂ℒ/∂φ_μ−∇ν(∂ℒ/∂φ_{μν}) equal to zero (covariant Hessian variables). Boundary flux and winding determine integrated constraints. A constant phase remains free.

For the stability operator work before conjugation. Write h for a complex variation, δu=2 Re(ψ̄h), δH twice the real polarized H pairing of ψ,h. Replace Z by Lψ in U,Y,H. Then

    DE h=−Qh+(F'H−V')h+ψ[(F''H−V'')δu+F'δH]
          +Q[ F'δu(κQψ+γPψ/2)+F(κQh+γPh/2)]
          +P[ F'δu(θPψ+γQψ/2)+F(θPh+γQh/2)].

The exact nonlinear remainder is ∫₀¹(1−t)D²E(ψ+th)[h,h]dt for smooth coefficients. The linearization acts over the reals, h=exp(iφ)(δa+iaδφ). For a regular time evolution a periodic solution requires the period map to fix its initial jet modulo symmetries. Its derivative is propagation by DE h=0 on the constrained tangent space. A multiplier outside the unit circle implies linear growth. Unit moduli alone do not prove nonlinear stability. At F=0 the fourth-time coefficient degenerates. No well-posed global jet map or physical periodic orbit is supplied. A temporal Floquet angle is not a log-mass frequency.

## 2. New rotation tests

Take ψ=exp(−iωτ)g(s,θ) on a planar annulus, s=ln(r/R₀), g(s+T,θ)=exp(iδ)g(s,θ). Allow nonconstant amplitude, nonradial phase and any rigid ω. Assume three repeated cells with derivatives through fourth order. At corresponding phases the equation divided by the common phase is

    E₀ + r⁻² E₂ + r⁻⁴ E₄=0.

Indeed Q=P+ω² on the rotating sector and P=r⁻²(∂s²+∂θ²). Differentiating r⁻² only shifts ∂s by −2. All three coefficients repeat modulo the phase. Three distinct radii invert a Vandermonde matrix. Thus each coefficient vanishes individually. In particular

    E₀/g=−ω²−V'(u)+κω⁴(F+uF').

If this function has no interval of zeros, continuity forces a constant modulus on a connected nonzero cell. An exactly tuned V is an explicit exception. For constant modulus the spatial second-order equation becomes

    [−1+(2κ+γ)ω²F] r² Pg
       + (2κ+γ)ω² F' g Re(ḡ r²Pg)=0.

Its real part after division by g requires either zero phase gradient or (2κ+γ)ω²(F+uF')=1. Hence generically rigid rotation cannot support this recurrence. Even at resonance, for g=a exp(i(t s+mθ)), the imaginary fourth-order coefficient divided by g is

    4(κ+θ+γ)F t(t²+m²).

This follows from applying P twice, with factors (it)²−m² and (it−2)²−m². All weight-derivative potential terms at fourth spatial order are real after division. Consequently t=0 under positive C,F. This last result needs just an open interval because the coefficients are then constant after division. No stability calculation can restore a nonexistent spiral. Non-rigid solutions, rescaled amplitudes, fewer repeated cells and independent multi-frequency motion remain outside the theorem.

A further necessary test applies to non-rigid variations. In the original field equation at F>0 the ratio of pure fourth s and fourth τ principal coefficients is C r⁻⁴/κ. Scalar normalization cancels. On a log interval of width L the best constant approximation to its logarithm has uniform error 2L. Under a fixed time unit even approximate simultaneous constancy within log tolerance ε requires L≤ε/2. This does not rule out low-frequency effective equations or a simultaneous rescaling of time.

## 3. Approximation, stability and geometry

For u exp(2αu)/ε²=x small, F=u exp(4αu) ε⁻⁴ (1−2x+O(x²)). For x large F=u⁻¹(1−2/x+O(x⁻²)). Both follow from (1+y)⁻² with remainder bounded by 3y² for y≥0. Matching requires an actual solution reaching x=1 with continuous field, slope and variational tractions. In a smooth vortex core a~r^|m| with differentiated asymptotics gives CF/r² proportional to r^(2|m|−2). Only unit winding can flatten that one coefficient at leading order. Neither the transition radius nor the remaining terms follow from winding. This is a candidate for an independent boundary-value calculation.

For a local frozen determinant p(z,s), a simple branch obeys z'=−p_s/p_z. With |p_s|≤B and |p_z|≥b>0 along it, the frequency drift is ≤BL/b and integrated phase error relative to the initial slope ≤BL²/(2b). This controls the local root only. A true solution also needs transport and residual control. Complex-root collisions invalidate the bound. No independent background supplies B,b. The centered-difference symbol test in check.py halves mesh twice on lengths 2,4 for t=0.5,1,2 and m=0,2. It tests the interior identity without imposing a fictitious periodic wall. These dimensionless probes are not physical fits.

For fixed shape g in d dimensions at fixed ω the reduced action along g(x/R) has three powers A R^d+B R^(d−2)+C₄ R^(d−4), including all temporal cross terms in A,B. Stationarity gives a quadratic in R². Unless identically zero there are at most two isolated positive radii. In the degenerate case no radius is selected. Fixed charge can change ω and escapes this argument. For changing shapes write geometric mass as ℏG_n/(cR_n) with G_n the normalized dimensionless curvature–torsion average. A return map needs both G_(n+1)/G_n and R_(n+1)/R_n. Even a stable shape fixed point leaves the radius multiplier unspecified. For a scale-equivariant map (g,s)↦(Tg,s+ℓ(g)), a contracting T near a fixed shape and continuous ℓ give a limiting mass ratio exp(−ℓ*) for positive continuous G. The derivative has a neutral translation direction. Any constant ℓ gives the same shape dynamics. No transition law, charge ensemble or scale origin selects it here.

The above deductions give an empty independent prediction set. The comparison targets listed in stage I are therefore unscored. Angular integration alone provides no frequency conversion by π. Even exact dilation covariance would leave an arbitrary phase origin. No finite uncertainty interval for k or λ follows.

## 4. Historical population comparison

From the repository root run the following with requirements.txt and requests installed. Only check.py is suitable for offline CI. The other scripts use the archived historical release indices and large HTTP ranges. Use a fresh cache and verify complete output before inference.

    python research/scale/second/check.py
    python research/scale/second/joint.py /tmp/historical-pe
    python research/scale/second/transfer.py /tmp/historical-pe
    python research/scale/second/injections.py /tmp/selection.npz

For x=ln total mass, define the joint detected log-density b(x,q,z) before harmonic modulation. For source y=x+β ln η with β=0,3/5,1 for total, chirp and reduced mass respectively, put d=β ln η. For detector-frame y add ln(1+z) to d. Inserting δ(y−x−d) into the joint integral gives the exact relative multiplier

    H(y)=∫ b(y−d,q,z) exp(−ikd) dq dz / ∫ b(y−d,q,z) dq dz.

Thus |H|≤1. Phase rotates by arg H and local frequency becomes k+Im(H'/H) away from zeros. A constant multiplier preserves k. A half-cycle mixture can erase it. Unweighted catalog phasors cannot substitute for H(y). Their chirp magnitudes are 0.926 and 0.885 and reduced-mass magnitudes 0.858 and 0.791 in GWTC-5 and 6. Nothing selects a new exponent. The source chirp coordinate was frozen empirically, so this transformation tests a hypothetical total-mass carrier.

Median splits use catalog component mass ratios and redshifts with ties assigned low. Low/high score sums are 3.56/6.39 and −1.80/7.30 for q, 14.78/−4.83 and 3.62/1.89 for redshift. The groups change across catalogs. They are diagnostics without independent significance. No common intrinsic frequency is identified.

Compare the original tilted KDE to the stage I KDE plus four-peak densities at weights 0.10, 0.25, 0.50. Use equal discrete prior weights, then marginalize over the common mixing fraction once per catalog. Log-sum-exp integrates the alternatives instead of choosing the largest likelihood. This accounts for the discrete grid only. The previously inspected peaks, widths, grid, frequency and KDE design preclude an independent model-selection claim.

GWTC-5 twice log likelihood advantages for the tilt are 3.847, 0.038, 5.065 respectively. The resulting model probabilities are 0.1211, 0.8131, 0.0659 conditional on the mixture family. Applying those weights unchanged to the joint 67-event GWTC-6 likelihood gives **−2.771** for tilt versus mixture. Omitting each GWTC-6 event in turn gives [−3.703,−1.548]. The sign survives every single deletion. This is retrospective predictive scoring using point estimates, not a physical population odds ratio. The tilt's advantage against the smooth KDE alone remains +5.502.

### Identification limit

With rate integrated out and a population f, the hierarchical likelihood scales as

    product_i mean_PE_i[f(θ)/π_i(θ)] / ξ(f)^N
    ξ(f)=sum_recovered f(θ_j)/proposal(θ_j) / N_generated

with campaign weights and exposure included as needed. Even perfect recovery counts do not determine the probability that a usable mass is published. For unknown inclusion S, the normalized detected law Sf/∫Sf is invariant under f→hf/∫hf, S→cS/h for bounded h bounded away from zero and sufficiently small positive c. This explicitly trades a bounded tilt for selection. A calibrated S and full prior support break that degeneracy. The stage I detected KDE cannot simply be reused as an intrinsic density with an additional selection factor.

Sources: [GWTC-6 PE](https://doi.org/10.5281/zenodo.24406113), [O4 injections](https://doi.org/10.5281/zenodo.22286580), [Essick 2025](https://arxiv.org/abs/2508.10638), [peak centers](https://arxiv.org/abs/2011.04502).

### Injection audit

Read 24 equally spaced blocks of 2,048 contiguous rows from 4,404,136 stored O4 injections. This is a systematic sample, without a random-sampling error model. Proxy P means at least one of gstlal, mbta and cwb-bbh p_astro ≥0.5. F means any of these or pycbc has FAR <1/year. P and F may come from different searches. Neither is the exact release criterion. Redshift and masses follow the injection proposal, including the upstream retention cut.

| Stored O4 era | q | Stored | P | P and F |
|---|---|---:|---:|---:|
| Before O4c | ≤0.5 | 3762 | 1556 | 1354 |
| Before O4c | >0.5 | 29006 | 12712 | 11170 |
| O4c | ≤0.5 | 1799 | 531 | 446 |
| O4c | >0.5 | 14585 | 4683 | 4064 |

Under the stored proposal only, applying the frozen exponential tilt changes log recovery efficiency by −0.00382 and −0.00311 before O4c and −0.00138 and −0.00167 during O4c (P then P and F). This is the log ratio of the mean tilt in recovered rows to its mean in stored rows. Changes in injection source distribution and recovery can both affect these values. They are not corrections to the historical test.

## 5. Ranked remaining work

1. Supply an externally normalized joint population and PE prior with campaign and publication selection. Compare the competing mixture on an untouched catalog under a separate protocol. The strongest empirical confounder survives leave-one-out.
2. Solve an on-shell unit-winding core through the regularization crossover. Specify V, charges, boundary flux and admissible time branch first. Test stability and phase drift rather than imposing a period.
3. For a non-rigid trajectory determine whether an independently derived combined time and radius map exists. A Poincaré section, physical return event and scale origin are missing.
4. Defer cross-system constants until the observable map selects a dimensionless eigenvalue.

Lean scope: noSpiral proves the abstract last cancellation assuming no zero divisors and positive norm for nonzero t expressed as nonvanishing. threeNodes is an integer example at nodes 1,2,4 only. Neither proves the full analytic theorem. The code imports Std and prints axiom dependencies. No upstream continuum theorem was promoted to a formal result.

### Joint posterior result

Retrieved aligned mass_ratio, redshift and chirp_mass_source from all 67 GWTC-6 files, using the archived label rule and matching chirp arrays at relative tolerance 10⁻⁶. HTTP range reads do not independently verify full-file checksums. No corresponding joint GWTC-5 extraction here. For 2,000 draws selecting one joint row independently per event, recompute the median split within each draw. Seed 20261220.

| Quantity | 2.5% | Median | 97.5% |
|---|---:|---:|---:|
| Spearman(score,q) | −0.015 | 0.197 | 0.400 |
| Spearman(score,z) | −0.271 | −0.110 | 0.054 |
| Lower q score sum | −6.987 | −1.668 | 3.237 |
| Higher q score sum | −0.473 | 4.148 | 8.882 |
| Total score sum | −3.314 | 2.355 | 8.082 |

The q association weakens relative to catalog medians. These are posterior propagation ranges under the released priors, neither a sampling confidence interval nor a significance test. Equal-event posterior-average phasors for d and d+ln(1+z) respectively are −0.479+0.628i and 0.211−0.019i. The latter mixes source and detector coordinates deliberately as a control. Neither measures intrinsic attenuation without conditional population weights. Raw external posterior samples are not redistributed.
