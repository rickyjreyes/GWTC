"""Post-run descriptive checks, never used to choose the model."""

import sys
from run import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

lock = json.loads((H / "training.json").read_bytes())
for name, digest in lock["config"].items():
    assert sha(H / name) == digest
ids = names(False)
events = samples(Path(sys.argv[1]), ids)
inj = campaign(np.concatenate(list(injections(sys.argv[2])), axis=1), False)
rng = np.random.default_rng(20261221)
samples_w = rng.dirichlet(np.ones(len(ids)), 5000) * len(ids)
rows = []
for fam in families:
    l, e, b = terms(events, inj, fam)
    w = np.array(lock["weights"][fam])
    total = logsumexp(l.sum(2) + w, axis=1)
    scatter = 2 * logsumexp((l @ samples_w.T) + w[:, :, None], axis=1)
    for i, link in enumerate(links):
        boot = scatter[i] - scatter[0]
        rows.append([fam, link, 2 * total[i], *np.quantile(boot, [0.025, 0.5, 0.975])])
df = pd.DataFrame(
    rows,
    columns=[
        "family",
        "link",
        "twice_log_prediction_relative",
        "low",
        "median",
        "high",
    ],
)
df.iloc[:, 2] -= df.iloc[0, 2]
df.to_csv(H / "sensitivity.csv", index=False)
print(df.to_string())
d = pd.read_csv(H / "diagnostics.csv")
r = df[df.link != "null"].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(8, 4.5))
for i, row in d.iterrows():
    color = "#116765" if row.link == "exp" else "#9e561a"
    ax.plot([r.low[i], r.high[i]], [i, i], color=color, lw=2)
    ax.scatter(row["T"], i, color=color)
ax.axvline(0, c="#555555", ls=":")
ax.set_yticks(range(6), [f"{a} / {b}" for a, b in zip(d.family, d.link)])
ax.set_title("GWTC-6 mixed-source sensitivity · incomplete")
ax.set_xlabel("Twice log predictive ratio and 95% event reweighting range")
ax.invert_yaxis()
fig.tight_layout()
fig.savefig(H / "sensitivity.svg")
