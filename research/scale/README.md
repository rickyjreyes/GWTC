# Can regularized confinement select a log chirp-mass frequency?

Richard J. Reyes, [WCT foundation](https://doi.org/10.5281/zenodo.15644222), [GWTC](https://doi.org/10.5281/zenodo.22256802). Independent technical audit of the specified equations. PHYSICAL_PREMISE_UNRESOLVED. No target-free numerical prediction survived. Targets were known beforehand. This is a deduction and retrospective diagnostic, without a blind comparison.

## 1. Exact change of variables

Use [S004 conventions](https://github.com/rickyjreyes/geometry_of_resonance/blob/9c7664f/docs/cross_paper/QUADRATIC_ACTION_AND_DISPERSION.md) and [R1–4](https://github.com/rickyjreyes/geometry_of_resonance/blob/9c7664f/docs/cross_paper/RADIAL_OPERATOR_AND_SHELL_SPECTRUM.md). For r=R₀ exp s, D=∂s, J=r^d, set

    P=r⁻²[D²+(d−2)D+Δsphere], Q=P−∂τ²
    u=|ψ|², F=u/(u+ε² exp(−2αu))²
    H=κ|Qψ|²+θ|Pψ|²+γ Re(Qψ conjugate(Pψ))
    U=F(κQψ+γPψ/2), Y=F(θPψ+γQψ/2).

The Euler equation after varying the conjugate field is

    −Qψ−V'(u)ψ+F'(u)Hψ+QU+PY=0.

All products remain inside differentiation. Measure J ds dΩ dτ. On radial walls the variation, up to overall orientation and conjugation, is

    r^(d−1) [δψ̄ ∂nψ+(U+Y)∂nδψ̄−δψ̄ ∂n(U+Y)]

with ∂n=±D/r. Fix field and normal derivative or set both independent coefficients to zero for free walls. Time variations compactly supported. At the origin impose Cartesian regularity, at infinity the original energy and decay requirements. No periodic identification. For a rotating field ψ=exp(iχ)h conjugate every derivative by replacing ∂ with ∂+i∂χ inside compositions, including angular and temporal derivatives. The real and imaginary equations then retain all mixing. No prescribed χ or orbit follows from this identity.

On a real radial static solution a put C=κ+θ+γ>0, b=Pa, B=4CaF'b. Both Hessian blocks take the exact form

    P(CF P·)−r⁻²[(D+d−2)(R D·)+R Δsphere]+W
    amplitude R=1−B, W=−V'−2a²V''+C(F'+2a²F'')b²+PB/2
    phase R=1, W=−V'+CF'b².

Include a constant multiplier in W for constrained stationary states and restrict perturbations to the tangent space. These are static tests only. Higher-time poles prevent inferring dynamical stability from positivity alone.

## 2. Local obstruction from the background itself

**Proposition.** In d=2, on any open annulus with nonvanishing smooth real radial stationary background, ε>0 and constant C>0, the full unprojected static phase equation at zero cannot have translation-invariant coefficients in s even after multiplication by a nonzero scalar function. The same argument excludes globally periodic normalized coefficients on the whole log line.

Proof. Restrict to angular order zero, allowed by radial symmetry. Multiply by r². Write A=CF(a²)/r²>0 and B₀=r²W. The equation is

    D²(A D²v)−D²v+B₀v=0.

The monic coefficients of D³,D²,1 are 2A'/A, A''/A−1/A, B₀/A. Constancy of the first makes A''/A constant, hence the second forces A constant, then B₀ constant. Global phase symmetry (or direct substitution of the stationary equation) gives v=a as a local solution. Thus a agrees on the annulus with a solution g of a constant-coefficient linear ODE extending real analytically to all real s. The identity CF(g²)=A R₀² exp(2s) extends there by real analyticity, even if the physical domain ends. The left side is bounded because F is continuous on [0,∞) and tends to zero at infinity. Contradiction. For globally periodic monic coefficients the same derivative identities force 1/A periodic, incompatible with A→0 at +∞. This second statement requires no analytic continuation. Neither argument assumes V analytic.

This rules out one way of deriving a universal Mellin spectrum. It does not exclude a single special oscillatory solution of a variable equation, a finite approximate band, field-dependent conjugation, discrete nonlinear orbits, or a different coupled background.

## 3. Ranked mechanism ledger

1. **Variable phase operator.** Above obstruction. Even relaxing self-consistency, constant A gives symbol Aξ⁴+ξ²+B₀. A nonzero pure oscillatory zero forces B₀<0 and a negative quadratic direction on the full line by broad smooth cutoffs. On a finite interval with v=v''=0, frequencies jπ/L follow from the Dirichlet sine basis. A zero at the first mode can be arranged by choosing B₀. L remains external. The mesh control squares the discrete Dirichlet Laplacian, varies A and doubles L. First frequency converges to π/L with second-order error, independent of A. Positive gap at B₀=0. This is a countermodel, not a computed WCT state.
2. **Amplitude or coupled sector.** In a hypothetical constant reduced form Aξ⁴+Rξ²+W with R<0, the minimum at ξ²=−R/(2A) has gap W−R²/(4A). Marginality needs equality, and any frequency is possible by varying R. Local freezing does not solve the background. In the homogeneous linear rail P r^z Y_l = r^(z−2) p(z)Y_l with p=(z−l)(z+l+d−2). The isolated nonzero fourth-order term forces p(z)p(z−2)=0 by independence of powers for a separated time mode. All roots real. A cubic or quintic term changes radial powers, so this proof concerns the linearized equation. In the [PDE rail](https://github.com/rickyjreyes/wct-pde), iψ_t=(P+k⋆²)²ψ−βuψ+γu²ψ, the independently supplied spatial k⋆ carries inverse length. Neither the spatial minimum nor the [FEM](https://github.com/rickyjreyes/wct-fem) manufactured tests fix an interval in log mass. A nonlinear return map needs an on-shell orbit, conserved charge, boundary data and transverse stability. No such map identified.
3. **Flux, winding and radius.** Closure fixes an integrated phase 2πn. With φ'=σ+J/w it fixes J=(2πn−∫σ)/∫w⁻¹ for positive w, leaving the phase origin free. Translation in s moves cosine phase by k times the shift. A physical reference mass is needed even if k is known. For a homologous dilation by t, curvature and torsion both scale by 1/t and normalized transported weights preserve that factor in Reyes's mass functional. A single preferred size supplies no sequence. For M_n proportional to n/R_n a constant ratio λ requires R_(n+1)/R_n=(n+1)/(nλ), correcting the simpler fixed-winding rule. Nonhomologous shapes add an unknown shape factor. The spiral pitch and harmonic order are both unconstrained.
4. **Binary transfer.** Let x=ln total mass, y=x+d, d=0.6 ln η. For a modulated density b(x,d)[1+Re(c exp(ikx))], the output relative harmonic coefficient is c times

    H(y)=∫b(y−d,d)exp(−ikd)dd / ∫b(y−d,d)dd.

   This exact pushforward also accommodates selection in b. Constant conditional d distribution at fixed y preserves frequency, attenuates by |H|≤1 and rotates phase. Two equal conditional weights separated by π/k cancel exactly. A varying phase shifts local frequency by ∂y arg H wherever nonzero. Independence at fixed x alone is insufficient. For an exponential tilt apply this per Fourier harmonic. Redshift adds ln(1+z) for detector-frame mass. Gaussian log error multiplies the raw density harmonic by exp(−k²σ²/2) in a translation-invariant convolution, with no general equivalent for a varying baseline.
5. **Cross-domain.** A power coordinate y=cx^p divides frequency by |p|. Angular averaging of exp(ikx) times an angular weight multiplies its coefficient, leaving k unchanged. No exponent π or universal reference phase follows. Sornette [DSI review](https://arxiv.org/abs/cond-mat/9707012) explains the forward implication. No common scale assignment passed the independent-input gate.

## 4. Historical diagnostics

Run python research/scale/check.py from the repository root. The theoretical prediction set was empty before comparison. Supplied log frequencies and implied exp(2π/k) are GWTC 9.7 → 1.91124, [Fe II](https://github.com/rickyjreyes/NIST/blob/4ddc394/RESULTS.md) 31.32653 → 1.22210, Fe II/π 9.97154 → 1.87782, CMS 7.02583 → 2.44562 and LHCb in ln q 15.22108 → 1.51104. Last two inputs supplied by requester. Native equality fails numerically. No common uncertainty model permits a significance statement. Phase 1.098235 rad remains empirical. Theoretical uncertainty is unidentified, with unrestricted phase modulo 2π.

GWTC-5/6 T=9.9502/5.5019. Single omissions span 9.280–10.816 and 4.834–6.373. Score rank correlations with catalog q are 0.028/0.398 and redshift −0.348/−0.049. Marginal phasor magnitudes about 0.93/0.89 are diagnostics only. Catalog medians are not joint samples. Archived GWTC-6 posterior mean T=2.313. The narrow equal-weight four-peak proxy (centers from [Tiwari and Fairhurst](https://arxiv.org/abs/2011.04502), log width 0.09) loses by 295.79 in twice log density. This proxy has no broad component and severely penalizes outliers. It cannot rule out an astrophysical mixture. No injection-adjusted conclusion without campaign weights, full PE priors, common support and matching detection cuts. See issue #27.

## Scope and proof audit

Targeted inspection, not exhaustive. Key additional sources were math b59519c DispersionMinimum.lean (conditional finite spatial minimum), wct-lean a1e3ab5 Locking.lean, eigen docs/phase_ii/COVARIANT_DILATION_THEOREM.md, mass V2 README, geometry_of_resonance 9c7664f cross-paper ledger and geometric scale audit, GWTC b3238ec and the archived validation. Four repositories required connector reads. Historical private trees, every manuscript and upstream Lean dependencies were not independently rebuilt. Scale.lean imports Std only and prints dependencies for three elementary logical steps. The differential equations, analytic continuation, statistics and physical assumptions remain outside those proofs.

### Sensitivity to a broad component

After observing the narrow proxy failure, mix that peak density into the training KDE at 10%, 25% and 50% by probability. On the same 67 events the frozen tilt minus mixture twice log likelihood is +0.917, −2.987 and −3.023 respectively. The conclusion reverses. These are all attempted mixture weights, exploratory and uncorrected for selection. They demonstrate the importance of a broad component, without identifying a generating population.
