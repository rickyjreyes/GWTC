"""Reconcile published IDs, then inspect PR 31 posterior support. No model scores."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
H = HERE.parent / "hierarchy"
ROOT = HERE.parents[1]
sys.path.insert(0, str(H))
from campaign_audit import WINDOWS
from pe_checks import load
from model import coords


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify(cache, download):
    path = ROOT / "validation/GWTC7/FROZEN_MANIFEST.json"
    require(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48",
        "manifest",
    )
    files = json.loads(path.read_bytes())["sha256"]
    require(len(files) == 21, "registered file count")
    require(
        hashlib.sha256((H / "training.json").read_bytes()).hexdigest()
        == "fd16380947e81a9880889e25580796261d024625c68617b0a3be0db00aaa1c41",
        "training",
    )
    for name, sha in files.items():
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == sha, name)
    for name, info in json.loads((HERE / "inputs.json").read_bytes()).items():
        local = cache / name
        if download and not local.exists():
            import requests

            response = requests.get(info["url"], timeout=60)
            response.raise_for_status()
            data = response.content
        else:
            data = local.read_bytes()
        require(hashlib.sha256(data).hexdigest() == info["sha256"], name)
        if not local.exists():
            cache.mkdir(exist_ok=True, parents=True)
            local.write_bytes(data)


def roster(cache):
    with ZipFile(cache / "06_events.zip") as z:
        bbh, full = [
            pd.read_csv(
                z.open("06_events/" + key + "_events.csv"), index_col="event_name"
            )
            for key in ("bbh_only", "full_spectrum")
        ]
    require(
        bbh.index.is_unique
        and full.index.is_unique
        and set(bbh.index) <= set(full.index),
        "population roster",
    )
    original = (
        pd.read_csv(H / "eligibility.csv").query("in_original").set_index("commonName")
    )
    require(original.index.is_unique, "duplicate original IDs")
    priors = pd.read_csv(H / "event_priors.csv", index_col="name")
    require(
        set(priors.index) == set(original.index) and priors.index.is_unique, "PE IDs"
    )
    old = pd.read_csv(
        ROOT / "validation/GWTC6_20261217/frozen_inputs/tables/gwtc_events_clean.csv"
    )
    split = pd.read_csv(
        ROOT
        / "validation/GWTC6_20261217/frozen_inputs/tables/gwtc_holdout_manifest.csv"
    )
    training = set(split.loc[split.split == "train", "event_name"])
    original_ids = [
        json.loads((H / "training.json").read_bytes())["names"],
        json.loads(
            (
                ROOT / "validation/GWTC6_20261217/results/gwtc6_included_events.json"
            ).read_bytes()
        )["names"],
    ]
    rows = []
    for i, ((lo, hi), size) in enumerate(zip(WINDOWS, [104, 67]), 5):
        ids = set(original.index[original.catalog_version == f"GWTC-{i}.0"])
        listed = set(bbh.index[bbh.catalog == f"GWTC{i}"])
        prior = training if i == 5 else set(old.commonName)
        require(
            len(ids) == size and ids == set(original_ids[i - 5]) and not ids & prior,
            "original IDs",
        )
        require((listed - ids) == (listed & prior), "unexplained roster gap")
        require(listed == set(full.index[full.catalog == f"GWTC{i}"]), "full list")
        with h5py.File(cache / f"search{i}.h5") as f:
            search = pd.DataFrame(f["search_summary"][:])
        search.index = search.gw_name.str.decode("ascii")
        search["per_year"] = search.far * 31557600
        in_run = search.gps_time.between(lo, hi, inclusive="left")
        require(
            search.index.is_unique and ids <= set(search.index[in_run]), "search IDs"
        )
        require(
            set(search.index[in_run & (search.per_year < 0.25)]) == listed, "FAR roster"
        )
        with h5py.File(cache / f"pe{i}.h5") as f:
            pe = f["summary_info"][:]
        available = {
            (r["gw_name"].decode(), r["result_samples_key"].decode()) for r in pe
        }
        for name in sorted(ids):
            r = search.loc[name]
            label = priors.at[name, "label"]
            require((name, label) in available, "missing archived label " + name)
            keep = name in listed
            preferred = bbh.at[name, "pe_label"] if keep else ""
            if keep:
                require(
                    any(
                        n == name
                        and (key == preferred or key.startswith(preferred + ":"))
                        for n, key in available
                    ),
                    "missing waveform " + name,
                )
            rows.append(
                dict(
                    event=name,
                    catalog=i,
                    far_per_year=r.per_year,
                    p_BBH=r.p_BBH,
                    p_NSBH=r.p_NSBH,
                    p_BNS=r.p_BNS,
                    bbh_majority=r.p_BBH > 0.5,
                    eligible=keep,
                    reason=(
                        "listed"
                        if keep
                        else ("FAR" if r.p_BBH > 0.5 else "FAR and non-BBH")
                    ),
                    archived_label=label,
                    lvk_population_label=preferred,
                )
            )
        print(
            f"GWTC-{i}: {len(listed)} listed, already public {sorted(listed-ids)}, "
            f"{len(ids & listed)} retained",
            file=sys.stderr,
        )
    return pd.DataFrame(rows).set_index("event")


def support(ledger, folder):
    meta = json.loads((H / "provenance.json").read_bytes())
    stats, samples = load(folder, meta)
    reference = pd.read_csv(H / "event_priors.csv")
    reference["absent_component_constraints"] = reference[
        "absent_component_constraints"
    ].fillna("")
    pd.testing.assert_frame_equal(
        stats, reference, check_dtype=False, check_exact=False, rtol=1e-12, atol=1e-12
    )
    rows = []
    for event, s in zip(stats.name, samples, strict=True):
        q = s["mass_ratio"]
        m1 = coords(s["chirp_mass_source"], q)
        m2 = m1 * q
        require(np.all(np.isfinite(m1 + m2) & (m2 > 0) & (q <= 1)), event)
        rows.append(
            dict(
                event=event,
                m2_le_2p5=int((m2 <= 2.5).sum()),
                m2_le_3=int((m2 <= 3).sum()),
                m1_gt_90=int((m1 > 90).sum()),
                m1_gt_120=int((m1 > 120).sum()),
                interior=int(((m2 >= 4) & (m1 <= 90)).sum()),
            )
        )
    cols = [
        "draws",
        "spin_prior",
        "off_axis_draws",
        "component_source_prior",
        "outside_mass_or_spin",
        "outside_inferred_distance",
        "absent_component_constraints",
    ]
    return ledger.join(stats.set_index("name")[cols]).join(
        pd.DataFrame(rows).set_index("event")
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--download", action="store_true", help="fetch missing historical tables only"
    )
    parser.add_argument(
        "--pe", type=Path, help="verified historical NPZ and JSON pairs"
    )
    args = parser.parse_args()
    verify(args.cache, args.download)
    events = roster(args.cache)
    if args.pe:
        events = support(events, args.pe)
    events.to_csv(sys.stdout, float_format="%.12g")
