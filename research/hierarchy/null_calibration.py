"""Matched-catalog scoring primitives and fail-closed calibration audit for PR 31.

The historical search file is a selection integral input. It cannot supply
the conditional PE response. No resampling of recovered truths as posteriors.
"""

import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm
from scipy.special import logsumexp
from history_audit import inputs, H, eligibility
from model import families, grid, predictive

ALPHA = 0.05 / 6
FIVE = 2.8665157188e-7 / 6
ERROR = 0.01 / 6
BUDGET = 200000


def score_batch(event_sums, selection, log_grid):
    """T for batches with PE importance integrals [batch, link, grid, event].

    event_sums and selection use the same intrinsic population measure.
    The hyperparameter is shared by the entire catalog. Test events never
    determine training weights. No per-event template selection is allowed.
    """
    x = np.asarray(event_sums)
    a = np.asarray(selection)
    w = np.asarray(log_grid)
    if x.ndim != 4 or x.shape[1:] != (2, len(grid), 67) or not len(x):
        raise ValueError("require 67 events, null and exp, full grid")
    if a.shape != (2, len(grid), 1) or w.shape != (2, len(grid)):
        raise ValueError("normalizer or weights")
    if not (
        np.isfinite(w).all()
        and np.allclose(logsumexp(w, axis=1), 0, atol=1e-9)
        and np.isfinite(x).all()
        and np.isfinite(a).all()
        and (x > 0).all()
        and (a > 0).all()
    ):
        raise ValueError("support or lock")
    return np.array([predictive(np.log(y) - np.log(a), w)[0][1] for y in x])


def tail_counts(hits, n):
    """One fixed experiment, independent unweighted catalogs only."""
    if (
        not isinstance(hits, (int, np.integer))
        or not isinstance(n, (int, np.integer))
        or not 0 <= hits <= n
        or n < 1
    ):
        raise ValueError("invalid count")
    interval = binomtest(int(hits), int(n)).proportion_ci(
        confidence_level=1 - ERROR, method="exact"
    )
    p = (hits + 1) / (n + 1)
    return dict(
        trials=int(n),
        hits=int(hits),
        p=p,
        p_bonferroni=min(1.0, 6 * p),
        lower=float(interval.low),
        upper=float(interval.high),
        z=float(norm.isf(p)) if p < 1 else None,
    )


def decision(observed, draws, blockers):
    if blockers or draws is None:
        return {
            "status": "INCOMPLETE",
            "reason": list(blockers) or ["missing matched catalogs"],
        }
    if (
        not np.isfinite(observed)
        or np.shape(draws) != (BUDGET,)
        or not np.isfinite(draws).all()
    ):
        raise ValueError("fixed calibration budget and finite statistics required")
    summary = tail_counts(int(np.count_nonzero(np.asarray(draws) >= observed)), BUDGET)
    summary["five_sigma"] = bool(observed > 0 and summary["upper"] <= FIVE)
    if observed <= 0 or summary["lower"] > ALPHA:
        summary["status"] = "FAIL"
    elif summary["upper"] < ALPHA:
        summary["status"] = "PASS"
    else:
        summary["status"] = "INCOMPLETE"
    return summary


def audit():
    d, _, meta = inputs()
    campaign = json.loads((H / "campaign.json").read_bytes())
    if campaign["sha256"] != meta["injection_sha256"]:
        raise ValueError("campaign digest")
    priors = pd.read_csv(H / "event_priors.csv")
    if priors.name.tolist() != d.index.tolist():
        raise ValueError("event-specific audit")
    prec = pd.read_csv(H / "precision.csv")
    pop = pd.read_csv(H / "population.csv")
    roster = eligibility(d)
    mismatch = roster[roster.in_original != roster.search_proxy].commonName.tolist()
    results = {}
    for family in families:
        row = pop[(pop.family == family) & (pop.selection == "PR31")].iloc[0]
        errors = prec[(prec.family == family) & (prec.selection_rule == "PR31")]
        blockers = [
            "no validated BBH/NSBH joint population and support proof",
            "no audited publication, veto and contamination model",
            "no validated end-to-end measurement generator or coverage test",
        ]
        if mismatch:
            blockers.append(
                "official roster disagrees with search proxy for " + ", ".join(mismatch)
            )
        if not campaign["pe_output"]:
            blockers.append("campaign has no PE response for recovered sources")
        if not campaign["pycbc_p_astro"]:
            blockers.append("missing PyCBC astrophysical probability")
        if (
            not priors.component_source_prior.all()
            or priors.outside_mass_or_spin.sum()
            or priors.outside_inferred_distance.sum()
        ):
            blockers.append("event-level prior check")
        if (priors.spin_prior != "isotropic_099").any():
            blockers.append(
                "no common precessing spin proposal across event posteriors"
            )
        if (priors.max_secondary_source <= 3).any():
            blockers.append("BBH-only zero empirical support")
        if min(row.ess5, row.ess6) < 20 or min(row.inj5, row.inj6) < 1000:
            blockers.append("ESS threshold")
        if (
            len(errors) != 3
            or not (errors[errors.scope != "joint"].total_se < 0.1).all()
        ):
            blockers.append("one or more log-ratio precision screens failed")
        results[family] = dict(
            observed_T6=row.T6, matched_trials=0, **decision(row.T6, None, blockers)
        )
    receipt = dict(
        analysis="historical",
        pooled_status="INCOMPLETE",
        pooled_additional_blocker="no replayable historical model selection procedure",
        planned_seed=20261220,
        family_alpha=ALPHA,
        family_five_sigma=FIVE,
        simultaneous_error_per_contrast=ERROR,
        fixed_budget=BUDGET,
        zero_hit_upper_at_budget=tail_counts(0, BUDGET)["upper"],
        zero_hit_trials_for_family_five=int(
            np.ceil(np.log(ERROR / 2) / np.log1p(-FIVE))
        ),
        families=results,
    )
    (H / "null_gates.json").write_text(
        json.dumps(receipt, indent=2, allow_nan=False) + "\n"
    )
    return receipt


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
