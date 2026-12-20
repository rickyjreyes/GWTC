# GWTC-7.0 prospective protocol

The public Git commit containing this manifest and its publication timestamp are the registration record. Use the original commit and the manifest digest posted with the PR. Rewrites or replacement registrations invalidate this protocol. Independent reviewers must confirm publication predates release and attest to absence of early access. Git supplies content addressing, not permanent custody or proof of blindness.

## Fixed design

Score the first complete official GWOSC GWTC-7.0 release once at its actual sample size. No interim looks, further releases, corrections chosen after scoring, subgroup substitution, tuning or exclusions based on scores. Absent data or unresolved provenance means blocked. Publish failures and deviations with original outputs. Reproduction may use only identical bytes.

Use the archived builder, primary commonName and p_astro ≥ 0.5. Require absence from the complete historical archive, finite positive source-frame chirp mass in solar masses and the original component fallback. Report missing masses. Unexpected IDs, ambiguous duplicates or GPS separation ≤1 s stop evaluation pending independent identity audit. Never drop ambiguous events to proceed. Review the official ID roster against all historical aliases before locking.

For x = ln M, use T = 2 Σ [a cos(9.7x) + b sin(9.7x) − ln Z]. Read a, b and Z directly from archived V4. Condition on N and use iid draws from the archived V3 Gaussian KDE in log mass. No parameter estimates or training updates. This tests a specified detected-event density, with no causal interpretation.

1. Primary, GWTC-7 only. One upper-tail test at alpha 0.05 and T > 0. Report unresolved intervals as inconclusive. Flag the nested one-sided 5σ threshold 2.866515718791933e-7 separately. A flag requires independent reproduction before interpretation.
2. Secondary, fixed 104 + 67 historical scores plus all primary events. Report the same reference thresholds and statistics descriptively. GWTC-5 was inspected before the mode freeze and both historical outcomes were known before this plan. Pooled p is nominal, without a selection correction. Conditional on history the valid prospective tail of the sum equals the primary tail.

Only the primary can reject. No alpha allocated to secondary or diagnostics. No combination of correlated tests. Neither endpoint alone establishes discovery of a physical mechanism.

## Calibration and forecasts

Use calibration.py. Integrate the wrapped Gaussian phase density through harmonic nine (omitted coefficients bounded by twice the sum of exp(−(jkh)²/2) for j ≥ 10, below 1e−78). Integrate cosine bins, then raise the zero-padded discrete characteristic function to N and invert. The sum changes by at most N half-bin widths. Shift the tail threshold both ways to bracket discretization. Require agreement with coarse bounds. Use 16384 intervals with 8192 cross-check, a 1e−12 numerical guard and no finite z for extreme unresolved tails. The guard is empirical, not a formal floating-point bound. MC cross-checks use add-one p, exact binomial 95% intervals on exceedance rates and inverse normal survival. Report all discrepancies. Zero hits do not demonstrate a tail threshold.

From the repository root run:

    python validation/GWTC7/run.py reproduce
    python validation/GWTC7/calibration.py

REPRODUCTION.json follows GWTC-5, GWTC-6, pooled order. Historical fine grid uses 32768 intervals. Seeds 20261014 (original), 20261220 (independent), 20261221 (million pooled). Forecasts are unconditional probabilities under fixed hypothetical populations. Realized evidence can fall as N rises.

## Release and audit

After public release, an independent custodian archives the complete GWOSC allevents JSON and official roster. Publish a JSON receipt before scoring with catalog "GWTC-7.0", official_names (sorted complete release commonNames, including previously seen), raw_sha256, manifest (registered digest), source URL and UTC retrieval time. Verify origin, completeness, alias review and both published hashes externally. Use a clean checkout at the registered commit, install requirements and run once in an empty output directory:

    python /path/to/GWTC/validation/GWTC7/run.py release MANIFEST_SHA allevents.json receipt.json RECEIPT_SHA

Archive GWTC7-endpoints.json and GWTC7-diagnostics.json, logs, software versions and hashes. Exclusive file creation protects local outputs. An external public audit record enforces one look across machines. Do not rerun endpoints to address missing diagnostics.

## Fixed sensitivity analyses

Always report all three V4 scenarios using the historical seeds and grid, individual score contributions and every leave-one-out T. No pruning. Separately use the first official matching PE and sensitivity release, all primary events, preferred combined source-frame posterior samples and corresponding recovered injection campaigns. If unavailable or incompatible report incomplete. Before physical scoring publish the PE archive hash, sample provenance, proposal, priors, exposure and recovery rules and independently audit weights. Run:

    python /path/to/GWTC/validation/GWTC7/run.py physical MANIFEST_SHA GWTC7-endpoints.json samples.npz PE_SHA

NPZ requires Unicode names in endpoint order, ell_NAME (natural log source chirp mass), weight_NAME (baseline population density divided by PE prior), inj_ell and inj_weight (baseline divided by injection proposal with campaign exposure for recovered injections), generated (total generated count). Use consistent measures including Jacobians. Baseline log mass is normal with mean ln 20 and SD 0.9. Hold nuisance conditionals common across hypotheses using the corresponding released injection conditional distribution given log mass. Require full common support and validated recovery matching the catalog cuts. Missing prior or proposal information blocks this check. Input preparation and validation require external LVK data and expertise.

Use fixed-hyperparameter rate-marginalized hierarchical likelihood with the repository ESS and variance gates. Compare the frozen tilt against baseline and a separate equal-weight log-normal mixture with log centers ln(8,14,26,45) and log SD 0.09 each. These are illustrative fixed peaks. Report relative 2 log likelihoods after detection correction, without calibrated p or population discovery claims. Failures of weight checks or numerical gates mean incomplete. No diagnostic changes either endpoint.
