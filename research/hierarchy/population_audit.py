"""Historical, fixed-grid likelihood audit. Never assigns a hierarchical tail."""

from pathlib import Path
import sys, json
import numpy as np
import pandas as pd
from scipy.special import logsumexp
import model as h
from history_audit import H, inputs, checked
from pe_checks import load
from null_calibration import score_batch


class Integral:
    """Carry paired null and tilt integration weights for the influence calculation."""

    def __init__(self, arrays, family):
        m, q, z, base, idx = arrays
        self.idx = np.asarray(idx)
        self.sizes = np.diff(np.r_[idx, len(m)])
        self.g = h.modulation(m * q**0.6 / (1 + q) ** 0.2)[1]
        self.weights = np.empty((len(h.grid), len(m)))
        for i, (a, b, r, p) in enumerate(h.grid):
            self.weights[i] = (
                h.mass_law(m, q, family, a, b, p, True) * base * (1 + z) ** r
            )
        if not (np.isfinite(self.weights).all() and (self.weights >= 0).all()):
            raise ValueError("invalid importance weights")

    def stats(self, ratio=1.0):
        sums = []
        ess = []
        for tilt in [1.0, self.g]:
            w = self.weights * (ratio * tilt)
            total = np.add.reduceat(w, self.idx, axis=1)
            if not (np.isfinite(total).all() and (total > 0).all()):
                raise ValueError("zero support")
            sums.append(total)
            ess.append(total**2 / np.add.reduceat(w * w, self.idx, axis=1))
        return np.array(sums), np.array(ess)

    def variance(self, total, coeff, ratio=1.0):
        # Delta method for the log ratio (before multiplying by two).
        # Include covariance across both hypotheses and every grid point.
        # Each group is one PE run or one injection campaign.
        influence = np.zeros(len(self.g))
        for i, w in enumerate(self.weights):
            plus = np.repeat(coeff[1, i] / total[1, i], self.sizes)
            minus = np.repeat(coeff[0, i] / total[0, i], self.sizes)
            influence += w * ratio * (plus * self.g - minus)
        # Each vector of grid coefficients has equal sum across hypotheses.
        np.testing.assert_allclose(np.add.reduceat(influence, self.idx), 0, atol=1e-8)
        squares = np.add.reduceat(influence**2, self.idx)
        return np.sum(squares * self.sizes / (self.sizes - 1))


def increments(ll, w):
    partial = logsumexp(w[:, :, None] + np.cumsum(ll, axis=2), axis=1)
    return np.diff(2 * (partial[1] - partial[0]), prepend=0.0)


def decomposition(ll, w, det, T, raw_point):
    """Gibbs identity evaluated under the null conditional grid weights."""
    v = ll.sum(axis=-1) + w
    logp = v - logsumexp(v, axis=1, keepdims=True)
    p = np.exp(logp[0])
    n = ll.shape[2]
    selection = -2 * n * np.dot(p, np.log(det[1, :, 0] / det[0, :, 0]))
    integrated = 2 * np.dot(p, (ll[1] - ll[0]).sum(axis=-1)) - selection
    shift = 2 * np.dot(p, w[1] - w[0])
    kl = 2 * np.dot(p, logp[0] - logp[1])
    out = dict(
        point=raw_point,
        PE_change=integrated - raw_point,
        selection=selection,
        training_shift=shift,
        grid_KL=kl,
    )
    np.testing.assert_allclose(sum(out.values()), T, atol=1e-8)
    return out


def contrast(l5, l6, w):
    u = np.full_like(w, -np.log(w.shape[1]))
    np.testing.assert_allclose(h.freeze(l5), w, rtol=0, atol=1e-8)
    t5, loo5 = h.predictive(l5, u)
    t6, loo6 = h.predictive(l6, w)
    full = np.concatenate([l5, l6], axis=2)
    t, loo = h.predictive(full, u)
    np.testing.assert_allclose(t, t5 + t6, rtol=0, atol=1e-8)
    chain = np.r_[increments(l5, u), increments(l6, w)]
    np.testing.assert_allclose(chain, increments(full, u), rtol=0, atol=1e-8)
    return dict(
        T5=t5[1],
        T6=t6[1],
        T171=t[1],
        chain=chain,
        loo=loo[1],
        by_stage=np.r_[loo5[1], loo6[1]],
        post=np.exp(h.freeze(full)),
    )


def diagnostic(family, ev, inj, raw, weights, spin, point, ref, check):
    det, ie = zip(*(i.stats(r) for i, r in zip(inj, spin)))
    ll = [np.log(x) - np.log(y) for x, y in zip(raw, det)]
    w = weights if check else h.freeze(ll[0])
    out = contrast(*ll, w)
    t = out["T6"]
    np.testing.assert_allclose(
        score_batch(raw[1][None], det[1], w), [t], rtol=0, atol=1e-9
    )
    if check:
        np.testing.assert_allclose(t, ref["T"], rtol=0, atol=1e-8)
        np.testing.assert_allclose(ie[1].min(), ref.min_inj_ESS, rtol=1e-9)
    p = out["post"]
    rows = []
    for scope, coefs in (
        ("GWTC6_conditional", [None, p]),
        ("GWTC6_with_training", [p - np.exp(w), p]),
        ("joint", [p, p]),
    ):
        pe_var = inj_var = 0.0
        for j, coef in enumerate(coefs):
            if coef is None:
                continue
            pe_var += ev[j].variance(raw[j], coef)
            inj_var += inj[j].variance(det[j], -ll[j].shape[2] * coef, spin[j])
        rows.append(
            dict(
                family=family,
                scope=scope,
                PE_se=np.sqrt(pe_var),
                selection_se=np.sqrt(inj_var),
                total_se=np.sqrt(pe_var + inj_var),
            )
        )
    out.update(
        dict(
            se=rows,
            inj5=ie[0].min(),
            inj6=ie[1].min(),
            terms=decomposition(ll[1], w, det[1], t, point),
            ll=ll,
            det=det,
            train_ess=1 / np.sum(np.exp(2 * w), axis=1),
        )
    )
    return out


def selection_bounds(ll, weights, det, missing):
    """Outer bounds if any fraction of each unknown row is includable.

    Keep the training lock fixed. Both model normalizers can only increase.
    Ignoring their correlation widens the interval.
    """
    base = weights + ll.sum(axis=2)
    lower = base - ll.shape[2] * np.log1p(missing[:, :, 0] / det[:, :, 0])
    lo, hi = logsumexp(lower, axis=1), logsumexp(base, axis=1)
    return 2 * (lo[1] - hi[0]), 2 * (hi[1] - lo[0])


def injection_jackknife(inj, raw, det, spin, w, blocks=12):
    """Alternate injection integral check. Hold the training lock fixed."""
    totals = []
    for k in range(blocks):
        idx = slice(k, None, blocks)
        part = inj.weights[:, idx]
        if np.ndim(spin):
            part = part * spin[idx]
        removed = np.stack([part.sum(axis=1), (part * inj.g[idx]).sum(axis=1)])
        ll = np.log(raw) - np.log(det - removed[:, :, None])
        totals.append(h.predictive(ll, w)[0][1] / 2)
    # Equal-sized interleaved blocks to within a row.
    return np.std(totals) * np.sqrt(blocks - 1)


def run(folder, cache):
    d, lock, meta = inputs()
    stats, events = load(folder, meta)
    if stats.name.tolist() != d.index.tolist():
        raise ValueError("PE order")
    receipt = json.loads((H / "campaign.json").read_bytes())
    if receipt["sha256"] != meta["injection_sha256"]:
        raise ValueError("campaign")
    sim = []
    spins = []
    for j, window in enumerate(receipt["windows"]):
        file = cache / f"o4{j}.npy"
        checked(file, window["sha256"])
        val = np.load(file, allow_pickle=False)
        arrays = h.campaign(val[:5], j == 0)
        if len(arrays[0]) != len(val[5]):
            raise ValueError("wrong campaign")
        sim.append(arrays)
        spins.append(val[5])
        if j == 1:
            unknown = cache / "unknown1.npy"
            checked(unknown, window["unknown_sha256"])
            candidates = np.load(unknown, allow_pickle=False)
            if candidates[3].max() > val[3].max():
                raise ValueError("changed distance quadrature")
            together = h.campaign(
                np.concatenate((val[:5], candidates[:5]), axis=1), False
            )
            missing = tuple(x[len(val[5]) :] for x in together[:4]) + ([0],)

    data = [h.event_arrays(a) for a in [events[:104], events[104:]]]
    ledger = d[["KDE"]].copy()
    ledger["stage"] = ["training"] * 104 + ["evaluation"] * 67
    ledger["PE_mean_KDE"] = [
        float(
            np.mean(
                2
                * np.log(h.modulation(e["chirp_mass_source"])[1] / h.F["normalizer_Z"])
            )
        )
        for e in events
    ]
    point = d.KDE.iloc[104:].sum() + 2 * 67 * np.log(h.F["normalizer_Z"])
    baseline = pd.read_csv(H / "diagnostics.csv")
    prior = pd.read_csv(H / "contributions.csv")
    summary = []
    decomposition_rows = []
    errors = []
    grids = []
    sensitivity = []
    for family in h.families:
        print("integrating", family, flush=True)
        ev = [Integral(a, family) for a in data]
        inj = [Integral(a, family) for a in sim]
        raw, ess = zip(*(e.stats() for e in ev))
        ref = baseline[(baseline.family == family) & (baseline.link == "exp")].iloc[0]
        np.testing.assert_allclose(ess[1].min(), ref.min_event_ESS, rtol=1e-9)
        weights = np.asarray(lock["weights"][family])[:2]
        for key, spin in [("PR31", [1.0, 1.0]), ("iso_selection", spins)]:
            result = diagnostic(
                family, ev, inj, raw, weights, spin, point, ref, key == "PR31"
            )
            cw = weights if key == "PR31" else h.freeze(result["ll"][0])
            miss = Integral(missing, family).stats(
                1.0 if key == "PR31" else candidates[5]
            )[0]
            bounds = selection_bounds(result["ll"][1], cw, result["det"][1], miss)
            se = injection_jackknife(inj[1], raw[1], result["det"][1], spin[1], cw)
            sensitivity.append(
                dict(
                    family=family,
                    selection_rule=key,
                    lower=bounds[0],
                    upper=bounds[1],
                    jackknife_selection_se=se,
                )
            )
            if key == "PR31":
                col = family + "_exp"
                for k, v in [("chain", col), ("by_stage", col + "_loo")]:
                    np.testing.assert_allclose(
                        result[k][104:], prior[v], rtol=0, atol=1e-8
                    )
                ledger[family + "_increment"] = result["chain"]
                ledger[family + "_stage_loo"] = result["by_stage"]
                ledger[family + "_joint_loo"] = result["loo"]
                ledger[family + "_min_ess"] = np.concatenate(
                    [a.min(axis=(0, 1)) for a in ess]
                )
                for i, g in enumerate(h.grid):
                    row = dict(
                        family=family,
                        grid=i,
                        alpha=g[0],
                        beta=g[1],
                        rate=g[2],
                        strength=g[3],
                    )
                    for j, tag in enumerate(("5", "6")):
                        for b, link in enumerate(["null", "exp"]):
                            row[tag + "_" + link] = result["ll"][j][b, i].sum()
                            row[tag + "_" + link + "_logselection"] = np.log(
                                result["det"][j][b, i, 0]
                            )
                    grids.append(row)
            tot = {k: result[k] for k in ("T5", "T6", "T171", "inj5", "inj6")}
            summary.append(
                dict(
                    family=family,
                    selection=key,
                    **tot,
                    per6=result["T6"] / 67,
                    retained=result["T6"] / d.KDE.iloc[104:].sum(),
                    ess5=ess[0].min(),
                    ess6=ess[1].min(),
                    grid_ess_null=result["train_ess"][0],
                    grid_ess_exp=result["train_ess"][1],
                    loo6_min=result["by_stage"][104:].min(),
                    loo6_max=result["by_stage"][104:].max(),
                    joint_loo_min=result["loo"].min(),
                    joint_loo_max=result["loo"].max(),
                    null_trials=0,
                    p6=None,
                    z6=None,
                    p171=None,
                    z171=None,
                    status="INCOMPLETE",
                )
            )
            decomposition_rows.append(
                dict(family=family, selection_rule=key, **result["terms"])
            )
            errors.extend([dict(selection_rule=key, **row) for row in result["se"]])
            print(key, tot, flush=True)
        del ev, inj
    stats.to_csv(H / "event_priors.csv", index=False)
    ledger.to_csv(H / "historical_ledger.csv", float_format="%.12g")
    for name, rows in [
        ("population", summary),
        ("precision", errors),
        ("components", decomposition_rows),
        ("grid_integrals", grids),
        ("selection_sensitivity", sensitivity),
    ]:
        pd.DataFrame(rows).to_csv(
            H / (name + ".csv"), index=False, float_format="%.15g"
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
