"""Descriptive frozen V4 scores by primary catalog label."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation/GWTC7"))
from calibration import C, F, V, calibrate, law, read, scores
from run import check, history, manifest, verify


def main():
    verify("aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48")
    check(len(read(manifest)["sha256"]) == 21, "inventory changed")
    split = pd.read_csv(F / "gwtc_holdout_manifest.csv")
    data = pd.read_csv(F / "gwtc_events_clean.csv")
    primary = data[data.is_primary_entry].set_index("commonName", verify_integrity=True)
    train = primary.loc[split.loc[split.split == "train", "event_name"]]
    train = train[np.isfinite(train.M_chirp) & (train.M_chirp > 0)]
    check(train.index.is_unique and len(train) == 173, "training sample changed")
    np.testing.assert_allclose(np.sort(np.log(train.M_chirp)), np.sort(C), rtol=0, atol=1e-12)
    four = train[train.catalog_version == "GWTC-4.1"]
    later = set(split.loc[split.split == "holdout", "event_name"])
    later.update(read(V / "results/gwtc6_included_events.json")["names"])
    check(len(four) == 88 and later.isdisjoint(train.index), "subset or overlap")
    groups = {name: scores(rows.M_chirp.to_numpy())
              for name, rows in train.groupby("catalog_version")}
    hist = history()
    groups.update({"GWTC-5": hist[:104], "GWTC-6": hist[104:]})
    order = ["GWTC-1-confident", "GWTC-2.1-confident", "IAS-O3a",
             "GWTC-3-confident", "GWTC-4.1", "GWTC-5", "GWTC-6"]
    check(set(groups) == set(order), "unexpected catalog")
    for end in range(2, len(order)):
        groups["Through " + order[end - 1]] = np.concatenate(
            [groups[key] for key in order[:end]])
    groups["4.1+5+6"] = np.r_[groups["GWTC-4.1"], hist]
    groups["5+6"] = hist
    groups["All"] = np.r_[scores(train.M_chirp.to_numpy()), hist]
    for name, sample in groups.items():
        for grid in (8192, 32768):
            print(name, calibrate(len(sample), sample.sum(), grid))
    # Invert the rounded null, moving past the boundary by one grid step.
    for n in (50, 60, 67, 75, 100):
        top, step, cdf = law(len(hist) + n, 32768)
        i = np.searchsorted(cdf, 2.8665157188e-7, side="left")
        target = top - (i - 1) * step - hist.sum()
        del cdf
        print("GWTC-7 target", calibrate(n, target, 32768))


if __name__ == "__main__":
    main()
