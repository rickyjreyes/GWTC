"""Offline release gate. No network operations."""

import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from calibration import D, V, R, F, read, scores, calibrate, mc, summary, k, a, b, Z, v4
from evaluate_future_gwtc import selected_names
import build_gwtc_table as builder
from gwtc_structured_null import StructuredNullParams, structured_fixed_statistic_null
from gwtc_hierarchical_fixed_mode import hierarchical_statistic, ess

manifest = D / "FROZEN_MANIFEST.json"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(pin):
    check(digest(manifest) == pin, "wrong external manifest digest")
    check(len(read(manifest)["sha256"]) >= 15, "incomplete manifest")
    for name, sha in read(manifest)["sha256"].items():
        check(digest(R / name) == sha, name)


def history():
    man = pd.read_csv(F / "gwtc_holdout_manifest.csv")
    hist = pd.read_csv(F / "gwtc_events_clean.csv")
    five = hist[
        hist.is_primary_entry
        & hist.commonName.isin(man.loc[man.split == "holdout", "event_name"])
        & np.isfinite(hist.M_chirp)
        & (hist.M_chirp > 0)
    ]
    five = dict(names=five.commonName.tolist(), M_chirp=five.M_chirp.tolist())
    six = read(V / "results/gwtc6_included_events.json")
    data = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
    data = data[data.is_primary_entry].set_index("commonName", verify_integrity=True)
    names = five["names"] + six["names"]
    check(
        len(set(names)) == len(names) == 171 and len(five["names"]) == 104,
        "historical overlap",
    )
    masses = data.loc[names].M_chirp.to_numpy()
    check(np.array_equal(masses, five["M_chirp"] + six["M_chirp"]), "historical drift")
    return scores(masses)


def reproduce():
    from calibration import pooled_check

    s = history()
    out = []
    for x in (s[:104], s[104:], s):
        n = len(x)
        T = x.sum()
        out.append(
            dict(
                fft=calibrate(n, T, 32768),
                coarse=calibrate(n, T),
                original_seed=mc(n, T),
                independent=mc(n, T, 100000, 20261220),
            )
        )
    out[-1]["direct_million"] = pooled_check(s.sum())
    return out


def select(df):
    old = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
    check(set(old.commonName) <= set(df.commonName), "incomplete cumulative history")
    check(df.commonName.notna().all(), "missing commonName")
    new = selected_names(
        df, old, read(V / "frozen_inputs/protocols/future_gwtc_v1.json")
    )
    check(
        new.commonName.str.fullmatch(r"GW[0-9]{6}_[0-9]{6}").all(),
        "unexpected identifier",
    )
    check(new.catalog_version.eq("GWTC-7.0").all(), "unexpected catalog")
    gps = new.GPS.to_numpy(float)
    check(
        np.isfinite(gps).all()
        and (np.diff(np.sort(gps)) > 1).all()
        and (np.abs(gps[:, None] - old.GPS.dropna().to_numpy()) > 1).all(),
        "possible alias",
    )
    good = new[np.isfinite(new.M_chirp) & (new.M_chirp > 0)]
    check(len(new) == len(set(new.commonName)), "duplicate")
    check(len(good) > 0, "no usable masses")
    return good, sorted(set(new.commonName) - set(good.commonName))


def endpoint(s):
    n = len(s)
    T = s.sum()
    res = calibrate(n, T, 16384)
    res["coarse"] = calibrate(n, T)
    res["mc"] = mc(n, T, 100000, 20261220)
    lo, hi = res["rounding_range"]
    check(
        res["coarse"]["rounding_range"][0] - 1e-12
        <= res["p"]
        <= res["coarse"]["rounding_range"][1] + 1e-12,
        "FFT disagreement",
    )
    for label, cut in [("alpha", 0.05), ("five_sigma", 2.866515718791933e-7)]:
        res[label] = (
            "below"
            if hi + 1e-12 < cut
            else "above" if lo - 1e-12 > cut else "unresolved"
        )
    return res


def robustness(s, names):
    n = len(s)
    out = {}
    for i, sc in enumerate(v4["structured_null_scenarios"]):
        null = structured_fixed_statistic_null(
            params=StructuredNullParams.from_dict(sc["params"]),
            n_events=n,
            k=k,
            a=a,
            b=b,
            normalizer=Z,
            null_n=10000,
            seed=2718281 + i * 1000003,
            grid_n=4096,
        )
        out[sc["name"]] = summary(int((null >= s.sum()).sum()), len(null))
    out["influence"] = {
        name: dict(score=float(x), leave_one_out_T=float(s.sum() - x))
        for name, x in zip(names, s)
    }
    return out


def physical(path, names):
    # Importance weights supply nuisance dimensions and divide out sampling priors.
    with np.load(path, allow_pickle=False) as z:
        check(z["names"].tolist() == names, "PE mismatch")
        generated = int(z["generated"].item())

        def pair(x, w):
            check(
                x.shape == w.shape
                and x.ndim == 1
                and np.isfinite(x).all()
                and np.isfinite(w).all()
                and (w >= 0).all()
                and w.sum() > 0,
                "invalid weights",
            )
            return x, w

        events = [pair(z["ell_" + n], z["weight_" + n]) for n in names]
        inj = pair(z["inj_ell"], z["inj_weight"])
        base = hierarchical_statistic(events, inj, k, a, b, generated)

        def peak(x):
            return np.mean(
                np.exp(-0.5 * ((x[:, None] - np.log([8, 14, 26, 45])) / 0.09) ** 2),
                axis=1,
            ) / (0.09 * np.sqrt(2 * np.pi))

        def compare(x, w):
            u = (
                w
                * peak(x)
                / (
                    np.exp(-0.5 * ((x - np.log(20)) / 0.9) ** 2)
                    / (0.9 * np.sqrt(2 * np.pi))
                )
            )
            v = w * np.exp(a * np.cos(k * x) + b * np.sin(k * x))
            check(min(ess(u), ess(v)) >= 20, "low comparison ESS")
            return np.log(v.sum() / u.sum())

        base["tilted_vs_four_peak_2logLR"] = float(
            2 * (sum(compare(*e) for e in events) - len(events) * compare(*inj))
        )
        return base


def evaluate(raw, lock, pin):
    verify(pin)
    receipt = read(lock)
    check(
        receipt["catalog"] == "GWTC-7.0"
        and receipt["raw_sha256"] == digest(raw)
        and receipt["manifest"] == pin,
        "wrong release",
    )
    events = read(raw)["events"]
    check(all(v.get("commonName") for v in events.values()), "missing ID")
    ids = [
        v["commonName"] for v in events.values() if v["catalog.shortName"] == "GWTC-7.0"
    ]
    check(
        len(ids) == len(set(ids)) and sorted(ids) == receipt["official_names"],
        "release mismatch",
    )
    old_names = set(pd.read_csv(V / "data/gwtc6_cumulative_clean.csv").commonName)
    check(
        {v["commonName"] for v in events.values()} - old_names == set(ids) - old_names,
        "unexpected release",
    )
    with tempfile.TemporaryDirectory() as tmp:
        csv = Path(tmp) / "clean.csv"
        builder.main(["--raw", str(raw), "--out", str(csv)])
        good, excluded = select(pd.read_csv(csv))
    names = good.commonName.tolist()
    s = scores(good.M_chirp.to_numpy())
    result = dict(
        receipt=digest(lock),
        names=names,
        invalid_mass=excluded,
        primary=endpoint(s),
        retrospective_pool=endpoint(np.r_[history(), s]),
    )
    return result, s


if __name__ == "__main__":
    if sys.argv[1:] == ["reproduce"]:
        print(json.dumps(reproduce(), indent=2))
    elif sys.argv[1] == "physical":
        _, _, pin, report, pe, sha = sys.argv
        verify(pin)
        check(digest(Path(pe)) == sha, "wrong PE lock")
        print(json.dumps(physical(Path(pe), read(Path(report))["names"]), indent=2))
    else:
        _, mode, pin, raw, lock, locksha = sys.argv
        check(
            mode == "release" and digest(Path(lock)) == locksha,
            "external receipt mismatch",
        )
        result, s = evaluate(Path(raw), Path(lock), pin)
        with open("GWTC7-endpoints.json", "x") as out:
            json.dump(result, out, indent=2, allow_nan=False)
        with open("GWTC7-diagnostics.json", "x") as out:
            json.dump(robustness(s, result["names"]), out, indent=2, allow_nan=False)
