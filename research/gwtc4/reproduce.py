"""Offline, descriptive GWTC-4.1 training-subset check."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "validation/GWTC7"))
from calibration import C, F, V, calibrate, read, scores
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
    check(len(four) == 88 and later.isdisjoint(four.index), "subset or overlap")
    s = scores(four.M_chirp.to_numpy())
    for sample in (s, np.concatenate([s, history()])):
        for grid in (8192, 32768):
            print(calibrate(len(sample), sample.sum(), grid))


if __name__ == "__main__":
    main()
