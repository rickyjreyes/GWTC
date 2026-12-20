"""Fixed-N design scenarios. These are independent KDE endpoints only."""

from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.fft import irfft, rfft, next_fast_len
from scipy.stats import norm
from history_audit import cal, H, inputs

SIZES = (50, 67, 100, 150, 200, 300, 500, 750, 1000, 1500, 2000)
SEED = 20261220
GRID = 2048


def empirical_law(scores, n, m, top, step):
    index = np.rint((top / n - scores) / step).astype(int)
    if index.min() < 0 or index.max() > m:
        raise ValueError("score support")
    p = np.bincount(index, minlength=m + 1) / len(scores)
    size = next_fast_len(n * m + 1)
    pmf = irfft(rfft(p, size) ** n, size)[: n * m + 1].clip(0)
    return top, step, np.cumsum(pmf / pmf.sum())


def forecast(scores):
    # Same Bayesian bootstrap draws as PR 31. No evaluation of future data.
    weights = np.random.default_rng(SEED).dirichlet(np.ones(len(scores)), 2000)
    mu = weights @ scores
    sd = np.sqrt(weights @ (scores**2) - mu**2)

    @lru_cache(maxsize=None)
    def predict(n, m=GRID):
        top, step, cdf = cal.law(n, m)
        crit = {
            z: top
            - step * (np.searchsorted(cdf, norm.sf(z) - 1e-12) - 1)
            + n * step / 2
            for z in (3, 4, 5)
        }
        del cdf
        alt = cal.law(n, m, mix=1)
        emp = empirical_law(scores, n, m, top, step)
        rows = []
        for z, cut in crit.items():
            # The frozen rule also asks for a positive statistic. Account for
            # quantization on the alternative side separately from the null.
            c = max(0.0, cut)
            bb = norm.sf((c - n * mu) / (np.sqrt(n) * sd))
            rows.append(
                dict(
                    N=n,
                    sigma=z,
                    cut=cut,
                    positive_cut=c,
                    frozen=cal.tail(alt, c),
                    empirical=cal.tail(emp, c),
                    empirical_lower=cal.tail(emp, c + n * step / 2 + 1e-10),
                    empirical_upper=cal.tail(emp, c - n * step / 2),
                    bb_mean=bb.mean(),
                    bb_low=np.quantile(bb, 0.025),
                    bb_high=np.quantile(bb, 0.975),
                )
            )
        return rows

    results = []
    for n in SIZES:
        fine = predict(n)
        for r, coarse in zip(fine, predict(n, GRID // 2)):
            results.append(
                {
                    **r,
                    **{
                        "coarse_" + k: coarse[k]
                        for k in ("frozen", "empirical", "bb_mean")
                    },
                }
            )
    pd.DataFrame(results).to_csv(
        H / "independent_power.csv", index=False, float_format="%.10g"
    )
    # Fixed planning grid, linear interpolation only between adjacent sizes.
    # Return every upward crossing. There is no assumption of monotonic power.
    sizes = sorted(
        set(SIZES)
        | set(range(50, 601, 25))
        | {650, 700, 800, 850, 900, 950, 1100, 1200, 1300, 1400, 1600, 1700, 1800, 1900}
    )
    five = pd.DataFrame([predict(n)[-1] for n in sizes])
    five.to_csv(H / "five_sigma_grid.csv", index=False, float_format="%.10g")
    hits = []
    for key in ("frozen", "empirical", "bb_mean"):
        for target in (0.50, 0.80, 0.90, 0.95):
            y = five[key].to_numpy()
            idx = np.flatnonzero((y[1:] >= target) & (y[:-1] < target))
            if not len(idx):
                hits.append([key, target, None, None, None])
            for j in idx:
                estimate = np.interp(target, y[j : j + 2], sizes[j : j + 2])
                hits.append([key, target, sizes[j], sizes[j + 1], round(estimate)])
    print(
        pd.DataFrame(
            hits, columns=["scenario", "power", "lower", "upper", "approx_N"]
        ).to_string(index=False)
    )
    print(
        "bootstrap P(mean>0)",
        (mu > 0).mean(),
        "mean central interval",
        np.quantile(mu, [0.025, 0.975]),
    )


if __name__ == "__main__":
    d, _, _ = inputs()
    forecast(d.KDE.to_numpy()[104:])
