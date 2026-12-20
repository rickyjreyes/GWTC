# GWTC-6 hierarchical robustness audit

**INCOMPLETE for all physical comparisons.** This retrospective study of Richard J. Reyes's [frozen GWTC prediction](https://doi.org/10.5281/zenodo.22256802) does not alter the prospective verdict. The original model is exponential in the harmonic. A linear factor with the same amplitude and phase is a different distribution. We report both. Only the former directly tests transfer of the original tilt.


## Executed mixed-population diagnostics

Training lock [966e5cd](https://github.com/rickyjreyes/GWTC/commit/966e5cdde4dab9bceec9cb6a073236c0b6067781) preceded O4c hierarchical scoring. SHA-256 of training.json is `fd16380947e81a9880889e25580796261d024625c68617b0a3be0db00aaa1c41`. Extracted 2,806,673 aligned mass ratio, redshift and source chirp mass samples across 104 O4b and 67 O4c events. The [provenance manifest](provenance.json) records official indexes and the 4,377,727,880 byte O4 file (verified MD5 41cc3f679bb594d9fd7952194e6597f7). All 67 test IDs were retained. Largest sampled secondary mass for GW250206_212530 was 2.24691 solar masses.

Every mixed-source row is **INCOMPLETE** for significance. T is twice the joint log predictive ratio. Retention divides T by 5.50192293. The last column gives the range of T after single deletions.

| Model with low-mass component | Link | T | T/event | Retention | Leave one out |
|---|---|---:|---:|---:|---:|
| PL+Peak | Original exp | 1.784 | 0.02663 | 32.4% | 1.200 to 2.638 |
| PL+Peak | Linear | 1.336 | 0.01994 | 24.3% | 0.791 to 2.280 |
| Two peaks | Original exp | 5.038 | 0.07519 | 91.6% | 3.438 to 5.883 |
| Two peaks | Linear | 4.632 | 0.06913 | 84.2% | 2.994 to 5.560 |
| Spline | Original exp | 3.870 | 0.05776 | 70.3% | 3.231 to 4.666 |
| Spline | Linear | 3.431 | 0.05121 | 62.4% | 2.830 to 4.314 |

[Full results](diagnostics.csv) · [Ordered contributions and deletion scores](contributions.csv) · [Recovery experiments](recovery.csv) · [Post-run sensitivity](sensitivity.csv)

The baseline choice matters more than any individual gain. The unmodulated spline outscored unmodulated PL+Peak by 19.062 in twice log predictive density. Even the modulated two-peak model trailed the unmodulated spline by 5.559. Within the spline family the original tilt still gained 3.870. The spline training weights concentrate over 99% on one grid point under each link, a reason to test a broader model independently.

All signs survived single deletions. However, a post-run Bayesian bootstrap of whole events (5,000 Dirichlet weight draws summing to 67, fixed training weights, reintegrated joint prediction) crossed zero in every case. Original exp 95% ranges were [−4.45,8.55], [−2.48,11.13], [−2.85,10.74] respectively. These are sensitivity ranges, not null p-values. The CSV prediction column compares all models to PL+Peak null. The interval columns compare each link to its own family null.

![Sensitivity of the six gains](sensitivity.svg)

Minimum O4c event and injection effective sample sizes exceeded 105 and 24,730. This does not verify prior coverage or the MC error gate. In 20,000 true-injection resamples per generator and comparison, positive scores occurred in 12.75–14.52% under the null and 86.07–87.24% under the tilt. A sign change is a much weaker test than exceeding a calibrated threshold. The recovery draws use different conditional statistics from the observed joint one. We do not use them to assign significance to observed scores.

The result supports further testing of a possible residual. It does not establish significant excess relative to conventional populations. Preserve PR 26 unchanged. A future analysis requires a validated joint NSBH/BBH population, audited event priors and end-to-end selection and PE simulations.

## Checks before evaluation

The [protocol](GWTC7_PREREGISTRATION.md) and diagnostic code were committed as 3ac2d0f before fitting. The existing GWTC-6 result, support audit, historical mixture results and posterior diagnostics were already known. No new analysis of this release can establish a second independent confirmation. O4b is training only for this extension. The original V3 KDE used its original earlier training population. No future data were used.

| Fixed cohort comparison | Status | Reason |
|---|---|---|
| Original prospective KDE | PASS under original rule | 83 of 10,000 null catalogs, add-one p=0.00840, 2.39σ one-sided |
| PL+Peak with BBH support above 3 solar masses | INCOMPLETE | Zero empirical PE support for one retained event |
| Two Gaussian peaks with same BBH cutoff | INCOMPLETE | Same |
| Spline-perturbed power law with same cutoff | INCOMPLETE | Same |
| Mixed-source extensions, both links | INCOMPLETE | Prior, support, selection, precision and calibration gates remain open |

All 67 catalog values give T=5.5019229284 or 0.08211825 per event. The posterior-average point score is 2.31308. This average is not a hierarchical statistic. See [ledger](reference.csv). From q≤1, m₂=Mc q^(2/5)(1+q)^(1/5)≤2^(1/5) Mc. Even the largest archived posterior draw for GW250206_212530 bounds m₂ by 2.26495. Thus the finite-sample likelihood estimates for the original cohort under these BBH-only choices are both zero. Their ratio is undefined. This does not prove a true posterior has compact support or disqualify every possible LVK model. We retain the event and keep the mixed diagnostic separate.

## Model and likelihood

[LVK GWTC-3](https://arxiv.org/abs/2111.03634), Power Law + Peak and Table VI, supplies the tapered mixture family. [GWOSC release](https://gwosc.org/GWTC-6.0/) describes P_astro and PE publication. [O4 sensitivity documentation](https://doi.org/10.5281/zenodo.22286580) defines draw weights. These reduced grids are analyst choices, not LVK posterior replicates.

Use source m₁, q=m₂/m₁, z. Power law m₁^(−α) on 3–90, taper both masses from 3 to 7, separately normalize conditional q^β with secondary taper. Gaussian 34±5, or equal mixture with 10±1.5, atop the power law before taper, numerical ceiling 120. The flexible diagnostic exponentiates a cubic spline on log mass with fixed knot pattern and two strengths. This is a limited sensitivity family. Marginalize equally over 16 grid combinations per family, α in {2,3.5}, β in {0,2}, rate exponent in {0,2.5}, peak fraction in {0.02,0.1} or spline strengths {0.2,1}. Rate density uses (1+z)^(rate−1) dVc/dz. For the separate mixed diagnostic add 1% uniform component masses on [2.5,15]×[1,2.5] before selection. This illustrative component has no inferred occurrence-rate meaning. Its q density includes the m₁ Jacobian. It does not cure every support mismatch.

Let h be the base population density times 1, exp(g) or 1+g, where g=A cos(k ln Mc−φ) with the identical archived constants. For each population grid point and run, conditional on detected count, use

    log L = Σ_i log mean_PE_i[h/π_i] − N log (Σ_recovered h w/p_draw / N_generated).

Intrinsic normalization of h cancels between terms, including for the linear link. The code drops common sample counts, generated counts and cosmology constants only from comparisons at fixed cohort. The PE integral is taken before logging. Each hypothesis has its own O4b posterior over the common prior grid. Freeze the normalized training log weights, then integrate the entire O4c likelihood jointly via log-sum-exp. Do not replace this by a product of separately marginalized event scores. Ordered ledger increments telescope to T. Leave-one-out columns recompute the joint score with each event removed and training weights held fixed. Relative T is descriptive and can exceed one or be negative.

The PE reduction assumes uniform detector-component masses and source-time volumetric redshift prior, yielding a divisor m₁(1+z)² after common volume/time cancellation. A spot check of GW250202_184902's released analytic priors found UniformInComponentsChirpMass, UniformInComponentsMassRatio and UniformSourceFrame with Planck15_LAL. We did not verify event-by-event prior bounds, all mixture labels, cosmology or spin distributions. The injection calculation divides by the source-component and redshift proposal with the inverse m₁ Jacobian, uses flat matter fraction 0.3089 and retains nuisance variables under their proposal law. Cancellation assumes consistent nuisance conditionals across PE, injections and model. This is not established. Event priors may be truncated. Missing spin and waveform-specific prior ratios prevent a full LVK likelihood.

Use maximum available p_astro ≥0.5 and minimum FAR <1/year across released searches, O4b and O4c separated at GPS 1422118818. This does not reconstruct all pipeline vetoes, missing statistics or contamination. The official O4 injection release lacks a PyCBC p_astro column. Treat all events as astrophysical in this sensitivity calculation. No points removed to improve likelihoods.

## Power and calibration

[Independent sample projections](kde_power.csv) and [figure](kde_power.svg) use exactly the original KDE score. Draw 20,000 future catalogs at each size from the empirical distribution of 67 scores. Obtain conservative critical scores from the frozen null convolution with worst-case rounding shift. Shading gives approximate 95% Bayesian bootstrap ranges over empirical score weights using a conditional normal approximation, 2,000 Dirichlet draws. These are scenarios under exchangeability, ignoring selection changes and measurement-systematic shifts. They are neither probabilities of a physical discovery nor calibrated hierarchical power. GWTC-7 and GWTC-8 would each use their own new eligible N. No event counts assumed. The retrospective cumulative 171-event 3.955σ reference cannot be added as independent future evidence.

The separate recovery check resamples actual recovered injections under each hypothesis and training grid, fixed N=67. It scores true source parameters with the generating grid index known, omitting detector noise and PE. A positive fraction is not power at a stated significance. Without event-level matched PE simulations and audited priors, neither a calibrated hierarchical p nor calibrated hierarchical 3σ–5σ projections are available. No inference specifically establishes WCT.

## Reproduction

Use Python 3.12, numpy 2+, the repository requirements and requests. From the root with a clean output location for the training lock, archive the committed training.json first if reproducing. Keep large data outside git. Retry range downloads after throttling. Require the official whole injection digest and complete PE IDs.

    H=research/hierarchy
    python "$H/reference.py"
    python "$H/download.py" /data/o4.hdf
    python "$H/joint.py" /data/train train
    python "$H/joint.py" /data/test test
    python "$H/provenance.py" /data/train /data/test /data/o4.hdf
    python "$H/run.py" freeze /data/train /data/o4.hdf
    python "$H/run.py" evaluate /data/test /data/o4.hdf --digest PRINTED_LOCK_SHA256
    python "$H/sensitivity.py" /data/test /data/o4.hdf
    python -m pytest -q

The public indexes contain expected MD5s. HTTP range extraction compares GWTC-6 chirp arrays to the archived values, with hashes for the derived arrays. It does not validate every byte of every PE HDF5 file. CI runs offline tests and the KDE reproduction only.
