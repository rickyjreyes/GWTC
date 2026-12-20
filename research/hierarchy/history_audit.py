"""Validate frozen artifacts and historical rosters without reading any future release."""

from pathlib import Path
import json, hashlib, sys
import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
R = H.parents[1]
D = R / "validation/GWTC7"
V = D.parent / "GWTC6_20261217"
sys.path.insert(0, str(D))
import calibration as cal

PIN = "aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48"
LOCK = "fd16380947e81a9880889e25580796261d024625c68617b0a3be0db00aaa1c41"


def checked(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"changed input {path}")
    return data


def inputs():
    man = json.loads(checked(D / "FROZEN_MANIFEST.json", PIN))
    if len(man["sha256"]) != 21:
        raise ValueError("manifest cardinality")
    for file, sha in man["sha256"].items():
        checked(R / file, sha)
    lock = json.loads(checked(H / "training.json", LOCK))
    for file, sha in lock["config"].items():
        checked(H / file, sha)
    meta = json.loads(
        checked(
            H / "provenance.json",
            "46cc977c159bbfa3eedd658583ffba40769f5294dd81cae529d2d6b0b5a17486",
        )
    )
    six = json.loads((V / "results/gwtc6_included_events.json").read_bytes())
    ids = lock["names"] + six["names"]
    if (
        len(lock["names"]) != 104
        or len(six["names"]) != 67
        or len(set(ids)) != 171
        or ids != [m["name"] for m in meta["posterior"]]
    ):
        raise ValueError("historical cohort")
    hist = pd.read_csv(cal.F / "gwtc_events_clean.csv")
    split = pd.read_csv(cal.F / "gwtc_holdout_manifest.csv")
    train = split.loc[split.split == "train", "event_name"]
    if len(train) != 225 or set(train) & set(ids):
        raise ValueError("original KDE split")
    good = hist[
        hist.is_primary_entry
        & hist.commonName.isin(train)
        & np.isfinite(hist.M_chirp)
        & (hist.M_chirp > 0)
    ]
    np.testing.assert_allclose(np.log(good.M_chirp), cal.C, rtol=0, atol=1e-13)
    choices = cal.v3["bandwidth_loo_loglik"]
    if (
        len(good) != 173
        or max(choices, key=choices.get) != "0.75"
        or cal.h != cal.v4["kde_bandwidth_frozen_from_v3"]
        or cal.k != 9.7
    ):
        raise ValueError("archived selection path")
    five = hist[
        hist.is_primary_entry
        & hist.commonName.isin(split.loc[split.split == "holdout", "event_name"])
        & (hist.M_chirp > 0)
    ].set_index("commonName", verify_integrity=True)
    table = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
    new = table[
        table.is_primary_entry
        & ~table.commonName.isin(hist.commonName)
        & (table.p_astro >= 0.5)
        & (table.M_chirp > 0)
    ]
    if set(five.index) != set(ids[:104]) or set(new.commonName) != set(ids[104:]):
        raise ValueError("eligibility mismatch")
    d = (
        table[table.is_primary_entry]
        .set_index("commonName", verify_integrity=True)
        .loc[ids]
    )
    np.testing.assert_array_equal(
        d.M_chirp, np.r_[five.loc[ids[:104]].M_chirp, six["M_chirp"]]
    )
    d["KDE"] = cal.scores(d.M_chirp.to_numpy())
    known = pd.read_csv(H / "diagnostics.csv")
    ledger = pd.read_csv(H / "contributions.csv")
    if ledger.name.tolist() != ids[104:]:
        raise ValueError("ledger order")
    for row in known.itertuples():
        np.testing.assert_allclose(
            ledger[row.family + "_" + row.link].sum(), row.T, rtol=0, atol=1e-9
        )
    return d, lock, meta


def eligibility(d):
    # Compare identities, never substitute the search proxy for published masses.
    table = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
    out = []
    for version, start, stop in [
        ("GWTC-5.0", 1396796418, 1422118818),
        ("GWTC-6.0", 1422118818, 1447516818),
    ]:
        cohort = table[
            table.is_primary_entry & table.catalog_version.eq(version)
        ].copy()
        cohort["in_window"] = (cohort.GPS >= start) & (cohort.GPS < stop)
        cohort["search_proxy"] = (
            cohort.in_window & (cohort.p_astro >= 0.5) & (cohort.far < 1)
        )
        cohort["in_original"] = cohort.commonName.isin(d.index)
        out.append(
            cohort[
                [
                    "commonName",
                    "catalog_version",
                    "p_astro",
                    "far",
                    "M_chirp",
                    "in_window",
                    "search_proxy",
                    "in_original",
                ]
            ]
        )
    audit = pd.concat(out)
    if set(audit.loc[audit.in_original, "commonName"]) != set(d.index):
        raise ValueError("missing official event")
    return audit


def historical():
    d, _, _ = inputs()
    audit = json.loads(
        checked(
            D / "REPRODUCTION.json",
            "f7548ebb34a5f9ba522508e404e2783a5257a9408a99c4231bb503af76c180f6",
        )
    )
    out = []
    for seg, ref in zip([d.iloc[:104], d.iloc[104:], d], audit):
        n = len(seg)
        t = seg.KDE.sum()
        np.testing.assert_allclose(t, ref["fft"]["T"], rtol=0, atol=1e-10)
        law = cal.law(n, 32768)
        top, step, cdf = law
        np.testing.assert_allclose(cal.tail(law, t), ref["fft"]["p"], rtol=1e-6)
        for x in np.unique(np.r_[np.arange(-35.0, 40.0, 0.25), t]):
            out.append(
                dict(
                    N=n,
                    T=x,
                    p=cal.tail(law, x),
                    lower=cal.tail(law, x + n * step / 2),
                    upper=cal.tail(law, x - n * step / 2),
                    observed=x == t,
                )
            )
        print(n, t, ref["fft"]["p"], ref["fft"]["z"])
    return pd.DataFrame(out)


if __name__ == "__main__":
    eligibility(inputs()[0]).to_csv(H / "eligibility.csv", index=False)
    historical().to_csv(H / "kde_null.csv", index=False, float_format="%.12g")
