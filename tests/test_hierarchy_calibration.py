"""Offline validation of PR 31 receipts, score algebra and failure gates."""

import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import pytest
from scipy.special import logsumexp

H = Path("research/hierarchy")
sys.path.insert(0, str(H.resolve()))
import history_audit as history
import population_audit as pop
import null_calibration as null
import kde_planning as power
import model
from campaign_audit import spin_ratio
from pe_checks import planck15_lal


def test_archived_kde_calibration():
    d, lock, meta = history.inputs()
    assert len(lock["names"]) == 104 and len(d) == 171
    assert sum(m["count"] for m in meta["posterior"]) == 2806673
    values = pd.read_csv(H / "kde_null.csv")
    observed = values[values.observed].set_index("N")
    ref = json.loads((history.D / "REPRODUCTION.json").read_bytes())
    for n, x, t in [
        (104, d.iloc[:104], ref[0]),
        (67, d.iloc[104:], ref[1]),
        (171, d, ref[2]),
    ]:
        np.testing.assert_allclose(observed.loc[n, "T"], x.KDE.sum(), atol=1e-9)
        np.testing.assert_allclose(observed.loc[n, "p"], t["fft"]["p"], rtol=1e-7)
        coarse = history.cal.calibrate(n, x.KDE.sum(), 1024)
        assert (
            coarse["rounding_range"][0]
            < observed.loc[n, "p"]
            < coarse["rounding_range"][1]
        )
    assert history.cal.mc(67, d.KDE.iloc[104:].sum())["count"] == 83
    assert observed.loc[171, "lower"] > 2.8665157188e-7


def test_hierarchical_chain_and_batch():
    # Pure algebra fixture. No event observations, simulations or injections.
    w = np.arange(2 * len(model.grid) * 67, dtype=float).reshape(2, -1, 67) / 1.0e5
    a = w[:, :, :4] * 0.7
    lock = model.freeze(a)
    result = pop.contrast(a, w, lock)
    assert result["T171"] == pytest.approx(result["T5"] + result["T6"])
    assert result["chain"].sum() == pytest.approx(result["T171"])
    norm = np.ones((2, len(model.grid), 1))
    predicted = null.score_batch(np.exp(w[None]), norm, lock)
    assert predicted[0] == pytest.approx(result["T6"])
    with pytest.raises(ValueError):
        null.score_batch(np.exp(w[None, :, :, :66]), norm, lock)
    with pytest.raises(ValueError):
        null.score_batch(np.exp(w[None]), norm * 0.0, lock)
    with pytest.raises(AssertionError):
        pop.contrast(a, w, lock + 0.1)
    lo, hi = pop.selection_bounds(w, lock, norm, 0.01 * norm)
    assert lo < predicted[0] < hi
    union = null.score_batch(np.exp(w[None]), norm * 1.01, lock)
    assert lo < union[0] < hi


def test_actual_search_schema_and_spin_reference():
    data = json.loads((H / "campaign.json").read_bytes())
    assert data["sha256"] == history.inputs()[2]["injection_sha256"]
    assert (
        data["stored"] == 4404136
        and not data["pycbc_p_astro"]
        and not data["pe_output"]
    )
    for window, n, unknown in zip(data["windows"], [493328, 401887], [15411, 10800]):
        assert window["proxy"] == n and window["far"] - n == unknown
    # Analytical identity at the reference proposal.
    a = {}
    for i in ("spin1_", "spin2_"):
        a[i + "magnitude"] = np.full(10, 0.3)
        a[i + "polar_angle"] = np.full(10, np.pi / 2)
        for k, v in [
            ("magnitude", 1 / 0.99),
            ("polar_angle", 0.5),
            ("azimuthal_angle", 1 / (2 * np.pi)),
        ]:
            a["lnpdraw_" + i + k] = np.full(10, np.log(v))
    np.testing.assert_allclose(spin_ratio(a), 1.0)
    a["spin1_magnitude"][3] = 0.999
    assert spin_ratio(a)[3] == 0
    assert np.all(np.diff(planck15_lal(np.array([0, 0.01, 1.0]))) > 0)


def test_calibration_budget_and_guard():
    assert null.decision(5.0, None, ["no PE"])["status"] == "INCOMPLETE"
    assert null.tail_counts(0, 10_000_000)["upper"] > 2.86651572e-7
    assert null.tail_counts(0, null.BUDGET)["upper"] > null.FIVE
    with pytest.raises(ValueError):
        null.decision(4.0, np.zeros(100000), [])
    # Counts exercise fixed-horizon logic only.
    x = np.zeros(null.BUDGET)
    assert null.decision(1.0, x, [])["status"] == "PASS"
    assert not null.decision(1.0, x, [])["five_sigma"]
    assert null.decision(0.0, x, [])["status"] == "FAIL"
    x[: round(null.ALPHA * len(x))] = 1.0
    assert null.decision(1.0, x, [])["status"] == "INCOMPLETE"
    assert null.decision(1.0, x, ["support"])["status"] == "INCOMPLETE"


def test_power_consistency():
    df = pd.read_csv(H / "independent_power.csv")
    assert len(df) == len(power.SIZES) * 3
    assert set(df.N) == set(power.SIZES)
    for _, t in df.groupby("N"):
        assert t.sigma.tolist() == [3, 4, 5]
        assert (np.diff(t.positive_cut) >= 0).all()
        assert (np.diff(t.empirical) <= 0).all()
    assert (df.positive_cut >= 0).all()
    assert (
        (df.empirical_lower <= df.empirical) & (df.empirical <= df.empirical_upper)
    ).all()
    for k in ["empirical", "frozen", "bb_mean"]:
        assert (df[k] - df["coarse_" + k]).abs().max() < 0.006
    assert df[df.sigma == 5].bb_mean.max() < 0.9


def test_reconstructed_grid_and_ledger():
    d, lock, _ = history.inputs()
    ledger = pd.read_csv(H / "historical_ledger.csv")
    assert ledger.commonName.tolist() == d.index.tolist()
    old = pd.read_csv(H / "contributions.csv")
    grid = pd.read_csv(H / "grid_integrals.csv")
    rows = pd.read_csv(H / "population.csv")
    assert len(rows) == 6 and (rows.status == "INCOMPLETE").all()
    assert (rows.null_trials == 0).all() and rows[
        ["p6", "z6", "p171", "z171"]
    ].isna().all().all()
    components = pd.read_csv(H / "components.csv")
    bounds = pd.read_csv(H / "selection_sensitivity.csv")
    for row, part, span in zip(
        rows.itertuples(), components.itertuples(), bounds.itertuples()
    ):
        assert row.family == part.family == span.family
        assert row.selection == part.selection_rule == span.selection_rule
        assert span.lower <= row.T6 <= span.upper
        assert (
            part.point
            + part.PE_change
            + part.selection
            + part.training_shift
            + part.grid_KL
            == pytest.approx(row.T6)
        )
        assert part.grid_KL >= -1e-9
        assert row.T5 + row.T6 == pytest.approx(row.T171)
        if row.selection != "PR31":
            continue
        f = row.family
        g = grid[grid.family == f]
        v5 = g[["5_null", "5_exp"]].to_numpy().T
        v6 = g[["6_null", "6_exp"]].to_numpy().T
        assert v5.shape == (2, 16)
        w = np.array(lock["weights"][f])[:2]
        np.testing.assert_allclose(
            v5 - logsumexp(v5, axis=1, keepdims=True), w, atol=1e-8
        )
        for expected, v in [(row.T5, v5), (row.T6, w + v6), (row.T171, v5 + v6)]:
            assert 2 * np.diff(logsumexp(v, axis=1))[0] == pytest.approx(
                expected, abs=1e-7
            )
        assert ledger[f + "_increment"].sum() == pytest.approx(row.T171, abs=1e-8)
        np.testing.assert_allclose(
            ledger[f + "_increment"][104:], old[f + "_exp"], atol=1e-9
        )
        np.testing.assert_allclose(
            ledger[f + "_stage_loo"][104:], old[f + "_exp_loo"], atol=1e-9
        )
        np.testing.assert_allclose(
            ledger[f + "_joint_loo"][104:], row.T5 + old[f + "_exp_loo"], atol=1e-9
        )


def test_no_dropped_aligned_spin_event():
    stats = pd.read_csv(H / "event_priors.csv").set_index("name")
    assert stats.index.tolist() == history.inputs()[0].index.tolist()
    row = stats.loc["GW250206_212530"]
    assert row.spin_prior == "aligned" and row.off_axis_draws == 0
    assert row.max_secondary_source < 2.25
    audit = json.loads((H / "null_gates.json").read_bytes())
    assert set(audit["families"]) == set(model.families)
    for item in audit["families"].values():
        assert (
            item["reason"]
            and item["matched_trials"] == 0
            and item["status"] == "INCOMPLETE"
        )


def test_frozen_eligibility_differs_from_search_proxy():
    df = history.eligibility(history.inputs()[0])
    only_search = df[df.search_proxy & ~df.in_original]
    only_real = df[df.in_original & ~df.search_proxy]
    assert only_search.commonName.tolist() == ["GW250210_123213"]
    assert only_real.commonName.tolist() == ["GW250206_212530"]
    assert only_search.M_chirp.isna().all()
    assert only_real.far.iloc[0] == 2.7
    pd.testing.assert_frame_equal(
        df.reset_index(drop=True), pd.read_csv(H / "eligibility.csv")
    )


def test_checksums():
    lines = (H / "CALIBRATION_SHA256SUMS.txt").read_text().splitlines()
    for line in lines:
        sha, name = line.split("  ", 1)
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == sha
    assert len(lines) > 20
