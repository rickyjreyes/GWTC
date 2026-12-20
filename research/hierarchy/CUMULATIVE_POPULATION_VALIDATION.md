# Cumulative population evidence through GWTC-6

**Retrospective likelihood calculated. Selection-adjusted cumulative significance INCOMPLETE.** All 104 GWTC-5 and 67 GWTC-6 events are included exactly once. A positive within-family score indicates a better joint prediction under the specified calculation. It cannot establish that the conventional family is adequate, or that a periodic component is necessary.

[Numerical results](population.csv) · [Grid likelihoods](grid_integrals.csv) · [171-event ledger](historical_ledger.csv) · [Selection and calibration](HIERARCHICAL_NULL_CALIBRATION.md) · [Reproduction](REPRODUCE_CALIBRATION.md)

## What was measured

| Family | T₅ training | T₆ predictive | T₁₇₁ joint | Joint T/event | Joint single-deletion range |
|---|---:|---:|---:|---:|---:|
| PL + Peak | 10.962129 | 1.784473 | 12.746601 | 0.074542 | 12.139 to 13.653 |
| Two peaks | 9.989702 | 5.037916 | 15.027618 | 0.087881 | 13.265 to 15.884 |
| Spline | 13.846733 | 3.870140 | 17.716872 | 0.103607 | 17.052 to 18.563 |

The original KDE has T₅ = 9.950186 and T₆ = 5.501923, giving T₁₇₁ = 15.452109. The spline's larger raw cumulative score is mostly from training. A larger T against a different null cannot be converted to a stronger detection claim. When reweighting only the injection spins and reintegrating O4b, the three joint scores are 12.7902, 15.0223 and 17.8413. The associated prior-support mismatch remains unresolved.

T₅ integrates the training likelihood against the fixed uniform template prior. This in-sample evidence term is distinct from evaluating the same events under their fitted posterior. T₆ integrates the full 67-event likelihood under the training posterior frozen separately for each hypothesis. T₁₇₁ is the joint evidence contrast. The three population families include the same illustrative low-mass extension as PR 31. No event is discarded to make a BBH-only model appear adequate.

## Why the evidence adds this way

Let b index null or exponential, j the 16 templates and r the campaign. Let Eᵢ be the average of the population density divided by the event sampling prior over joint posterior draws. Let Dᵣ be the injection-weighted recovered population integral. For the population h, the same factor exp(g) multiplies **both** E and D in the tilted hypothesis. Any intrinsic normalization of h cancels at fixed detected count.

```text
Lᵣ(b,j) = Σᵢ log Eᵢ(b,j) − Nᵣ log Dᵣ(b,j)
Z₅(b) = Σⱼ exp[L₅(b,j)] / 16
w₅(b,j) = exp[L₅(b,j)] / (16 Z₅(b))
Z₆|₅(b) = Σⱼ w₅(b,j) exp[L₆(b,j)]
Z₁₇₁(b) = Σⱼ exp[L₅(b,j) + L₆(b,j)] / 16 = Z₅(b) Z₆|₅(b)
```

Taking twice the difference of log Z between hypotheses gives T₁₇₁ = T₅ + T₆. The code omits factors common to both hypotheses and all templates. The normalized training probabilities alone lose the evidence constants. Recovering T₅ therefore required the original O4b posterior integrals. We matched the [committed weights](training.json), verified the joint sum directly and reproduced every original O4c exponential increment and deletion score. The three scores use the same data and cannot be combined as independent experiments.

In the [ledger](historical_ledger.csv), each increment is the difference in successive marginalized prefix scores in locked ID order. Increments depend on order, while their sum does not. Stage deletion omits one event from that stage, with O4b weights fixed for O4c. Joint deletion omits an event from the full evidence and includes its effect on training if the event was in O4b. No deletion changes a reported cohort. The PE mean of the KDE point score is a diagnostic. The population likelihood averages importance weights **before** taking logs.

## Explaining attenuation

For each family let p and q be the normalized template weights after multiplying the training weights by all 67 event factors, respectively under null and tilt. These weights are an identity for interpreting the joint integral. They never update a prediction used for evaluation. Write gᵢ for the harmonic at the catalog point. Then

```text
point          = 2 Σᵢ gᵢ
PE change      = 2 Eₚ Σᵢ log(Eᵢ,tilt / Eᵢ,null) − point
selection      = −2 N Eₚ log(Dtilt / Dnull)
training shift = 2 Eₚ log(w₅,tilt / w₅,null)
grid term      = 2 KL(p || q)
T₆             = point + PE change + selection + training shift + grid term
```

This follows by substituting p and q into the definition of KL divergence and canceling log normalizers. The reference-grid choice affects the allocation. The sum is exact within numerical precision. The PE term mixes measurement spread, shifts relative to the published point, and the family-dependent mass, q and redshift prior. The selection term is the normalization of a detected population under the search proxy. Neither is a causal estimate of noise or detector bias. For KDE the corresponding correction to point is −2N log Z with the frozen Z.

| Family | Point | PE change | Selection | Training shift | Grid term | T₆ |
|---|---:|---:|---:|---:|---:|---:|
| PL + Peak | 12.2470 | -0.2035 | -10.6465 | 0.3823 | 0.0052 | 1.7845 |
| Two peaks | 12.2470 | -0.0582 | -9.9754 | 1.8978 | 0.9267 | 5.0379 |
| Spline | 12.2470 | -1.4630 | -6.9138 | -0.0007 | 0.0007 | 3.8701 |

For PL + Peak, the observed 3.7175 drop from the KDE score decomposes into −3.9015 from the change in detected-population normalization (−10.6465 versus −6.7451), −0.2035 from the integrated event term relative to the catalog point and +0.3875 from training weights and grid integration. The isotropic selection perturbation alone shifts its T₆ by only −0.0159. Thus most of the arithmetic reduction here is in the baseline-dependent normalization. This calculation cannot distinguish which part is intrinsic population shape and which part is detection or publication bias. It gives no basis to attribute the drop to a particular Gaussian peak. Sampling variability remains substantial.

The effective number of training templates, 1/Σw², is 2.39 and 1.88 for PL + Peak (null then tilt), 1.94 and 1.83 for two peaks and 1.003 and 1.004 for the spline. A grid of 16 models therefore represents little residual shape uncertainty in the spline calculation. Its apparent precision cannot stand in for flexible population inference. See the [full decomposition](components.csv) and [selection sensitivity](selection_sensitivity.csv).


## Historical selection audit

1. The [original split](../../validation/GWTC6_20261217/frozen_inputs/tables/gwtc_holdout_manifest.csv) contains 225 earlier training IDs. The 173 finite positive primary chirp masses reproduce the archived log centers. They are disjoint from all 171 scored IDs. The archived leave-one-out objective picks multiplier 0.75. We checked that record without rescanning or fitting any parameter.
2. The [V3 selection code](../../scripts/fit_frozen_gwtc_unbinned_kde_mode.py) documents earlier inspection of GWTC-5. The [V4 record](../../validation/GWTC6_20261217/frozen_inputs/tables/gwtc_v4_frozen_structured_null.json) also acknowledges the previous V2/V3 looks. These files describe individual choices, but give no prospective decision rule for which analyses, nulls, links or results would have been pursued or reported under different observed outcomes. Replaying just the final fitter would condition away those decisions. No selection probability or trial factor was invented.
3. The [original GWTC-6 test](../../validation/GWTC6_20261217/VALIDATION_REPORT.md) was prospective against the KDE. The conventional models were examined after that outcome. Their training weights precede hierarchical evaluation, yet the decision to perform this comparison already reflects knowledge of GWTC-6. These analyses measure retrospective robustness.
4. In a conditional prospective test, the training evidence is fixed. Including that constant in both the observed and simulated sums leaves the tail probability unchanged. The historical KDE 3.955σ uses an unconditional, fixed-model reference. It is neither an independent prospective significance nor a population-adjusted one.
5. Any GWTC-7 result belongs to the [original registration](../../validation/GWTC7/PROTOCOL.md). This audit changes no future test, stopping rule, event definition or registered input.
