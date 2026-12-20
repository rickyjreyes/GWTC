"""Descriptive GWTC-6 posterior diagnostics. No importance or selection weights."""

import sys, json
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

V = Path("validation/GWTC6_20261217")
names = json.loads((V / "results/gwtc6_included_events.json").read_text())["names"]
f = json.loads(
    (V / "frozen_inputs/tables/gwtc_v4_frozen_structured_null.json").read_text()
)["fixed_mode"]
rng = np.random.default_rng(20261220)
draws = []
phasors = []
for name in names:
    with np.load(Path(sys.argv[1]) / (name + ".npz")) as p:
        m, q, z = [p[key] for key in ["chirp_mass_source", "mass_ratio", "redshift"]]
    assert m.shape == q.shape == z.shape and np.all(
        (q > 0) & (q <= 1) & (m > 0) & (z >= 0)
    )
    k = f["k"]
    phase = k * np.log(m)
    s = 2 * (
        f["a_cos"] * np.cos(phase)
        + f["b_sin"] * np.sin(phase)
        - np.log(f["normalizer_Z"])
    )
    d = 0.6 * np.log(q / (1 + q) ** 2)
    phasors.append([np.exp(-1j * k * u).mean() for u in [d, d + np.log1p(z)]])
    draws.append(np.stack([q, z, s])[..., rng.integers(len(q), size=2000)])
draws = np.array(draws)
print("Marginal phasors", np.mean(phasors, axis=0))
stats = []
for sample in draws.transpose(2, 0, 1):
    q, z, s = sample.T
    stats.append(
        [
            spearmanr(q, s).statistic,
            spearmanr(z, s).statistic,
            s[q <= np.median(q)].sum(),
            s[q > np.median(q)].sum(),
            s.sum(),
        ]
    )
print("rho(q), rho(z), low q T, high q T, all T")
print(np.percentile(stats, [2.5, 50, 97.5], axis=0))
