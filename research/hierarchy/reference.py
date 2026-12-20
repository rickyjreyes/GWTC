"""Reference-only ledger and conditional power, never a hierarchical significance."""

from model import *
import pandas as pd, sys
from scipy.stats import norm
from scipy.fft import rfft, irfft, next_fast_len
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "validation/GWTC7")
import calibration as cal

H = Path(__file__).resolve().parent
d = json.loads((V / "results/gwtc6_included_events.json").read_bytes())
names = d["names"]
s = cal.scores(np.array(d["M_chirp"]))
assert len(s) == 67 and abs(s.sum() - 5.5019229284) < 1e-8
pe = np.load(V / "results/gwtc6_pe_chirp_mass_source.npz")
upper = np.array([max(pe[n]) * 2**0.2 for n in names])
ledger = pd.DataFrame(
    dict(
        name=names,
        T=s,
        loo=s.sum() - s,
        posterior_T=[cal.scores(pe[n]).mean() for n in names],
        m2_upper=upper,
    )
)
ledger.to_csv(H / "reference.csv", index=False)
print(ledger.loc[ledger.m2_upper.idxmin()], s.sum(), s.mean(), ledger.posterior_T.sum())
# empirical generating laws: equal event weights and Bayesian bootstrap uncertainty.
# Only the KDE null is used here. Posterior uncertainty not folded into this projection.
rng = np.random.default_rng(20261220)
weights = rng.dirichlet(np.ones(len(s)), 2000)
mean = weights @ s
sd = np.sqrt(weights @ (s * s) - mean**2)
rows = []
for n in [50, 67, 100, 150, 200, 300, 400, 500, 750, 1000, 1250, 1500, 1750, 2000]:
    top, step, cdf = cal.law(n, 1024)
    for z in [3, 4, 5]:
        i = np.searchsorted(cdf, norm.sf(z))
        cut = top - step * (i - 1) + n * step / 2
        probs = norm.sf((cut - n * mean) / (sd * np.sqrt(n)))
        # compare with direct empirical resampling for unperturbed data
        count = sum((rng.choice(s, (500, n)).sum(1) >= cut).sum() for _ in range(40))
        rows.append(
            [
                n,
                z,
                cut,
                count,
                count / 20000,
                probs.mean(),
                *np.quantile(probs, [0.025, 0.975]),
            ]
        )
df = pd.DataFrame(
    rows,
    columns=[
        "N",
        "sigma",
        "conservative_grid_cut",
        "hits",
        "empirical",
        "BB_mean_CLT",
        "BB_low",
        "BB_high",
    ],
)
df.to_csv(H / "kde_power.csv", index=False)
fig, ax = plt.subplots(figsize=(7, 4))
for z, g in df.groupby("sigma"):
    ax.plot(g.N, g.empirical, "o-", label=f"{z}σ")
    ax.fill_between(
        g.N.to_numpy(), g.BB_low.to_numpy(), g.BB_high.to_numpy(), alpha=0.1
    )
ax.set(
    xlabel="New eligible events",
    ylabel="Probability",
    title="Historical resampling against the KDE only",
    ylim=(0, 1.02),
)
ax.legend()
fig.tight_layout()
fig.savefig(H / "kde_power.svg")
