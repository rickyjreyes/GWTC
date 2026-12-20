"""Read only the PR 31 events and verify decoded columns before use."""

import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import h5py
import numpy as np

V = Path("validation/GWTC6_20261217")

H = Path(__file__).resolve().parent
META = json.loads((H / "provenance.json").read_bytes())
KEYS = ["chirp_mass_source", "mass_ratio", "redshift"]
SPINS = ["a_1", "a_2", "tilt_1", "tilt_2"]
PARAM = (
    KEYS
    + SPINS
    + [
        "chi_1",
        "chi_2",
        "mass_1",
        "mass_2",
        "chirp_mass",
        "luminosity_distance",
        "cos_tilt_1",
        "cos_tilt_2",
        "phi_12",
        "phi_jl",
        "mass_1_source",
        "mass_2_source",
    ]
)


def digest(data, keys):
    h = hashlib.sha256()
    for key in keys:
        h.update(np.asarray(data[key], dtype="<f8").tobytes())
    return h.hexdigest()


def verify(data, m):
    if len(data[KEYS[0]]) != m["count"] or digest(data, KEYS) != m["decoded_sha256"]:
        raise ValueError("PE digest: " + m["name"])


def prior(group):
    d = group.get("priors/analytic")
    if not isinstance(d, h5py.Group):
        return {}
    return {
        k: np.atleast_1d(d[k][()]).astype(str).tolist()
        for k in PARAM
        if k in d and isinstance(d[k], h5py.Dataset)
    }


def read(job):
    import requests
    from joint import pe

    item, size, folder = job
    name = item["name"]
    path = folder / (name + ".npz")
    out = folder / (name + ".json")
    if path.exists() and out.exists():
        with np.load(path) as d:
            verify(d, item)
        return
    try:
        with requests.Session() as client:
            client.headers.update({"User-Agent": "gwtc-validation-range-reader/1.0"})
            f = pe.HTTPRangeFile(item["source"], size, client)
            with h5py.File(f, "r") as h:
                label, labels = pe.pick_label(h)
                ps = h[label]["posterior_samples"]
                keys = ps.dtype.names if isinstance(ps, h5py.Dataset) else list(ps)
                vals = {k: np.array(ps[k]) for k in KEYS + SPINS if k in keys}
                verify(vals, item)
                priors = {
                    l: prior(h[l])
                    for l in labels
                    if l == label or (label.endswith(":Mixed") and l.startswith("C00:"))
                }
                meta = dict(
                    name=name,
                    label=label,
                    priors=priors,
                    spin_fields=[k for k in SPINS if k in vals],
                )
                meta["spin_sha256"] = digest(vals, meta["spin_fields"])
                np.savez(path, **vals)
                out.write_text(json.dumps(meta, indent=2) + "\n")
                print(
                    name,
                    label,
                    meta["spin_fields"],
                    list(priors),
                    f.fetched,
                    flush=True,
                )
    except Exception as e:
        print("ERROR", name, repr(e), flush=True)
        return name


def main(folder, workers):
    import requests

    folder.mkdir(exist_ok=True, parents=True)
    sizes = {}
    for number in ("20348005", "20348006", "24406113"):
        record = META["records"][number]
        path = (
            V / "data/raw/zenodo/record_24406113.json"
            if number == "24406113"
            else folder / (number + ".json")
        )
        if not path.exists():
            r = requests.get(record["url"], timeout=60)
            r.raise_for_status()
            path.write_bytes(r.content)
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != record["index_sha256"]:
            raise ValueError("index digest: " + number)
        for entry in json.loads(raw)["files"]:
            sizes[entry["links"]["self"], entry["checksum"]] = entry["size"]
    with ProcessPoolExecutor(workers) as pool:
        fail = list(
            filter(
                None,
                pool.map(
                    read,
                    [
                        (m, sizes[m["source"], m["expected"]], folder)
                        for m in META["posterior"]
                    ],
                ),
            )
        )
    if fail:
        raise SystemExit("retry: " + str(fail))


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 4)
