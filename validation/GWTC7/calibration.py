"""Frozen KDE score law via wrapped Gaussian Fourier series and linear convolution."""

import json, sys
from pathlib import Path
import numpy as np
from scipy.fft import next_fast_len, rfft, irfft
from scipy.stats import norm, binomtest

D = Path(__file__).resolve().parent
R = D.parents[1]
V = D.parent / "GWTC6_20261217"
F = V / "frozen_inputs/tables"
sys.path.insert(0, str(R / "scripts"))
from gwtc_unbinned_kde import fixed_model_null


def read(path):
    return json.loads(path.read_bytes())


v3 = read(F / "gwtc_v3_frozen_unbinned_kde_mode.json")
v4 = read(F / "gwtc_v4_frozen_structured_null.json")
f = v4["fixed_mode"]
k, a, b, Z = [f[x] for x in ("k", "a_cos", "b_sin", "normalizer_Z")]
A = np.hypot(a, b)
C = np.array(v3["train_ell"])
h = v3["selected_bandwidth"]


def scores(m):
    x = k * np.log(m)
    return 2 * (a * np.cos(x) + b * np.sin(x) - np.log(Z))


def law(n, m=8192, mix=0):
    # PMF of rounded cosine, integrated exactly within each bin up to Fourier truncation
    t = np.arccos(1 - 2 * (np.arange(m) + 0.5) / m)
    cdf = t / np.pi
    for j in range(1, 10):
        cdf += (
            2
            / np.pi
            * np.sin(j * t)
            / j
            * np.cos(j * (k * C - np.arctan2(b, a))).mean()
            * np.exp(-0.5 * (j * k * h) ** 2)
        )
    q = np.diff(np.r_[0, cdf, 1])
    y = 2 * (A * np.linspace(1, -1, m + 1) - np.log(Z))
    if mix:
        alt = q * np.exp(y / 2)
        q = (1 - mix) * q + mix * alt / alt.sum()
    size = next_fast_len(n * m + 1)
    p = irfft(rfft(q, size) ** n, size)[: n * m + 1]
    np.maximum(p, 0, out=p)
    return n * y[0], 4 * A / m, np.cumsum(p / p.sum())


def tail(L, T):
    top, step, cdf = L
    i = int(np.floor((top - T) / step))
    return float(cdf[min(i, len(cdf) - 1)]) if i >= 0 else 0.0


def calibrate(n, T, m=8192):
    L = law(n, m)
    p = tail(L, T)
    bounds = [tail(L, T + s * n * L[1] / 2) for s in (1, -1)]
    return dict(
        N=n,
        T=float(T),
        p=p,
        z=float(norm.isf(p)) if 1e-12 < p < 1 else None,
        rounding_range=bounds,
        grid=m,
    )


def summary(r, B):
    p = (r + 1) / (B + 1)
    return dict(
        count=int(r),
        trials=B,
        p=float(p),
        CI95=list(binomtest(int(r), B).proportion_ci()),
        z=float(norm.isf(p)) if r < B else None,
    )


def mc(n, T, B=10000, seed=20261014):
    null = fixed_model_null(
        kde_centers=C,
        bandwidth=h,
        n_events=n,
        k=k,
        a=a,
        b=b,
        normalizer=Z,
        null_n=B,
        seed=seed,
    )
    return summary(int((null >= T).sum()), B)


def forecast():
    print("# Forecast of independent endpoint power\n")
    print(
        "Approximate percent reaching each one-sided threshold. Each triplet is frozen alternative / GWTC-6 attenuation / GWTC-5 attenuation. The latter mix the alternative with the null using the two historical posterior-to-point score ratios as mixture fractions (stress scenarios, not fitted effects). Rounded-grid FFT, 4096 intervals.\n"
    )
    print("| New events | 3σ | 4σ | 5σ |\n|---:|---:|---:|---:|")
    for n in (50, 67, 104, 150, 200, 300, 400, 500):
        top, step, cdf = law(n, 4096)
        crit = [top - step * (np.searchsorted(cdf, norm.sf(z)) - 1) for z in (3, 4, 5)]
        rows = []
        for mix in (1, 2.313 / 5.5019, 8.09 / 9.95018558):
            L = law(n, 4096, mix)
            rows.append([tail(L, t) * 100 for t in crit])
        print(
            "|",
            n,
            "|",
            " | ".join(" / ".join(f"{p:.3g}" for p in col) for col in zip(*rows)),
            "|",
        )


if __name__ == "__main__":
    forecast()


def pooled_check(T):
    rng = np.random.default_rng(20261221)
    count = 0
    for _ in range(500):
        x = k * (rng.choice(C, (2000, 171)) + h * rng.standard_normal((2000, 171)))
        count += int(
            (2 * (a * np.cos(x) + b * np.sin(x) - np.log(Z)).sum(axis=1) >= T).sum()
        )
    return summary(count, 1000000)
