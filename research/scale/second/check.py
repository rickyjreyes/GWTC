"""Offline historical diagnostics. Run from repository root."""

from pathlib import Path
import numpy as np
import pandas as pd
import json, sys
from scipy.special import logsumexp
from scipy.stats import spearmanr

# Rigid rotation: imaginary part of exp(-i phase) r^4 Laplacian squared
for L in (2.0, 4.0):
    for m in (0, 2):
        for t in (0.5, 1.0, 2.0):
            errors = []
            for N in (32, 64, 128):
                h = L / N
                p = lambda z: 2 * (np.cosh(z * h) - 1) / h**2 - m * m
                errors.append(
                    abs((p(1j * t) * p(1j * t - 2)).imag - 4 * t * (m * m + t * t))
                )
            assert errors[-1] < errors[0] / 12
            print("L,m,t,errors", L, m, t, errors)

# No selected theoretical frequency. Known observational inputs below.
V = Path("validation/GWTC6_20261217")
read = lambda p: json.loads((V / p).read_text())
data = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
data = data[data.is_primary_entry].set_index("commonName")
f = read("frozen_inputs/tables/gwtc_v4_frozen_structured_null.json")["fixed_mode"]
v = read("frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json")
k = f["k"]


def score(m):
    t = k * np.log(m)
    return 2 * (
        f["a_cos"] * np.cos(t) + f["b_sin"] * np.sin(t) - np.log(f["normalizer_Z"])
    )


def density(x, c, h):
    return logsumexp(-0.5 * ((x[:, None] - c) / h) ** 2, axis=1) - np.log(len(c) * h)


weights = np.array([0.1, 0.25, 0.5])
for i, path in enumerate(
    ["positive_control/gwtc5_holdout_events.json", "results/gwtc6_included_events.json"]
):
    d = data.loc[read(path)["names"]]
    d = d[d.M_chirp > 0]
    x = np.log(d.M_chirp.values)
    s = score(d.M_chirp.values)
    q = d.mass_2_source.values / d.mass_1_source.values
    z = d.redshift.values
    eta = q / (1 + q) ** 2
    for label, b in [("total", 0), ("chirp", 0.6), ("reduced", 1)]:
        H = np.mean(np.exp(-1j * k * b * np.log(eta)))
        print(label, abs(H), np.angle(H))
    for name, u in [("q", q), ("z", z)]:
        for lo in [True, False]:
            mask = (u <= np.median(u)) == lo
            print(name, lo, mask.sum(), s[mask].sum())
    ratio = density(x, np.log([8, 14, 26, 45]), 0.09) - density(
        x, v["train_ell"], v["selected_bandwidth"]
    )
    lr = np.log1p(weights[:, None] * np.expm1(ratio))
    if not i:
        logw = lr.sum(1) - np.log(3)
        print("5: tilt minus fixed mixtures", s.sum() - 2 * lr.sum(1))
    else:
        diff = lambda a: s[a].sum() - 2 * (
            logsumexp(logw + lr[:, a].sum(1)) - logsumexp(logw)
        )
        loo = [diff(np.arange(len(s)) != j) for j in range(len(s))]
        print(
            "5 weights, 6 predictive difference and LOO",
            np.exp(logw - logsumexp(logw)),
            diff(slice(None)),
            min(loo),
            max(loo),
        )
        with np.load(V / "results/gwtc6_pe_chirp_mass_source.npz") as pe:
            print("PE mean", sum(score(pe[n]).mean() for n in d.index))
        if len(sys.argv) > 1:
            rows = []
            for n in d.index:
                with np.load(Path(sys.argv[1]) / (n + ".npz")) as p:
                    rows.append(
                        [p[key].mean() for key in ("mass_ratio", "redshift")]
                        + [score(p["chirp_mass_source"]).mean()]
                    )
            print("joint posterior means rank correlations", spearmanr(rows).statistic)
