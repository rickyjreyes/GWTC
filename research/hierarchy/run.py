"""Freeze training weights, then evaluate. All reduced model outputs diagnostic."""

from model import *
import argparse, pandas as pd

H = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def names(train):
    if not train:
        return json.loads((V / "results/gwtc6_included_events.json").read_bytes())[
            "names"
        ]
    d = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
    prior = json.loads((V / "positive_control/gwtc5_holdout_events.json").read_bytes())[
        "names"
    ]
    return d[
        d.is_primary_entry & d.commonName.isin(prior) & (d.M_chirp > 0)
    ].commonName.tolist()


def samples(folder, ids):
    ret = []
    for n in ids:
        with np.load(folder / (n + ".npz"), allow_pickle=False) as p:
            ret.append(dict(p))
    return event_arrays(ret)


def inspect(ids, arrays):
    m, q, z, base, idx = arrays
    maxima = np.maximum.reduceat(m * q, idx)
    return {n: float(x) for n, x in zip(ids, maxima) if x <= 3}


def fit(train, inj):
    return {
        family: freeze(terms(train, inj, family)[0]).tolist() for family in families
    }


def analyze(test, inj, locked, ids):
    ledger = pd.DataFrame({"name": ids})
    rows = []
    for family in families:
        l, e, b = terms(test, inj, family)
        w = np.array(locked[family])
        t, loo = predictive(l, w)
        # Chain rule increments integrate over hyperparameters, in locked ID order
        partial = logsumexp(w[:, :, None] + np.cumsum(l, axis=2), axis=1)
        for j in (1, 2):
            key = family + "_" + links[j]
            ledger[key] = np.diff(2 * (partial[j] - partial[0]), prepend=0.0)
            ledger[key + "_loo"] = loo[j]
            rows.append(
                dict(
                    family=family,
                    link=links[j],
                    status="INCOMPLETE",
                    T=t[j],
                    per_event=t[j] / len(ids),
                    relative=t[j] / 5.501922928433937,
                    min_event_ESS=e[[0, j]].min(),
                    min_inj_ESS=b[[0, j]].min(),
                    min_loo=min(loo[j]),
                    max_loo=max(loo[j]),
                )
            )
    return pd.DataFrame(rows), ledger


def recovery(inj, family, w):
    # Conditional true-injection diagnostic. No simulated measurement or calibrated event p.
    m, q, z, base, _ = inj
    mc = m * q**0.6 / (1 + q) ** 0.2
    g = modulation(mc)
    rng = np.random.default_rng(20261220)
    out = []
    for j in (1, 2):
        for truth in (0, j):
            results = []
            for i, num in enumerate(rng.multinomial(20000, np.exp(w[truth]))):
                if num == 0:
                    continue
                a, b, r, p = grid[i]
                wt = mass_law(m, q, family, a, b, p, True) * base * (1 + z) ** r
                t = 2 * np.log(g[j] / np.average(g[j], weights=wt))
                prob = wt * g[truth]
                results.extend(rng.choice(t, (num, 67), p=prob / prob.sum()).sum(1))
            out.append(
                [
                    family,
                    links[j],
                    links[truth],
                    np.mean(results),
                    np.std(results),
                    np.mean(np.array(results) > 0),
                ]
            )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["freeze", "evaluate"])
    ap.add_argument("folder", type=Path)
    ap.add_argument("inj", type=Path)
    ap.add_argument("--digest")
    a = ap.parse_args()
    train = a.mode == "freeze"
    lock = H / "training.json"
    cfg = {x: sha(H / x) for x in ["model.py", "run.py", "GWTC7_PREREGISTRATION.md"]}
    if not train:
        if sha(lock) != a.digest:
            raise ValueError("training digest")
        frozen = json.loads(lock.read_bytes())
        if frozen["config"] != cfg:
            raise ValueError("changed code")
    ids = names(train)
    assert len(ids) == len(set(ids)) == (104 if train else 67)
    assert not set(names(True)) & set(names(False))
    events = samples(a.folder, ids)
    print("zero BBH support", inspect(ids, events), flush=True)
    inj = campaign(np.concatenate(list(injections(a.inj)), axis=1), train)
    if train:
        record = dict(config=cfg, weights=fit(events, inj), names=ids)
        with lock.open("x") as f:
            json.dump(record, f, indent=2, allow_nan=False)
        print(sha(lock))
    else:
        results, ledger = analyze(events, inj, frozen["weights"], ids)
        results.to_csv(H / "diagnostics.csv", index=False)
        ledger.to_csv(H / "contributions.csv", index=False)
        print(results.to_string(), flush=True)
        recovery_rows = []
        for family in families:
            recovery_rows += recovery(inj, family, np.array(frozen["weights"][family]))
        pd.DataFrame(
            recovery_rows,
            columns=[
                "family",
                "link",
                "generator",
                "mean_T",
                "sd_T",
                "fraction_positive",
            ],
        ).to_csv(H / "recovery.csv", index=False)
