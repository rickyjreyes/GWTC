from pathlib import Path
import sys, json, requests, numpy as np, h5py
from concurrent.futures import ProcessPoolExecutor

V = Path("validation/GWTC6_20261217")
sys.path.insert(0, str(V / "scripts"))
import extract_pe_chirp_mass as pe


def one(n):
    path = Path(sys.argv[1]) / f"{n}.npz"
    if path.exists():
        return
    try:
        m = next(
            x
            for x in files
            if "-" + n + "-" in x["key"] and x["key"].endswith("PEDataRelease.hdf5")
        )
        with requests.Session() as client:
            obj = pe.HTTPRangeFile(m["links"]["self"], m["size"], client)
            with h5py.File(obj, "r") as f:
                p = f[pe.pick_label(f)[0]]["posterior_samples"]
                vals = {
                    k: np.array(p[k])
                    for k in ["mass_ratio", "redshift", "chirp_mass_source"]
                }
                if n in six:
                    with np.load(V / "results/gwtc6_pe_chirp_mass_source.npz") as ref:
                        np.testing.assert_allclose(
                            vals["chirp_mass_source"], ref[n], rtol=1e-6
                        )
                np.savez(path, **vals)
                print(n, "ok", flush=True)
    except Exception as err:
        print(n, str(err)[:140], flush=True)
        raise


six = json.loads((V / "results/gwtc6_included_events.json").read_text())["names"]
if __name__ == "__main__":
    import pandas as pd

    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True, parents=True)
    files = json.loads((V / "data/raw/zenodo/record_24406113.json").read_bytes())[
        "files"
    ]
    names = six
    if sys.argv[2] == "train":
        files = []
        for num in [20348005, 20348006]:
            path = out / f"{num}.json"
            if not path.exists():
                r = requests.get(f"https://zenodo.org/api/records/{num}", timeout=60)
                r.raise_for_status()
                path.write_bytes(r.content)
            files += json.loads(path.read_bytes())["files"]
        names = json.loads(
            (V / "positive_control/gwtc5_holdout_events.json").read_bytes()
        )["names"]
        d = pd.read_csv(V / "data/gwtc6_cumulative_clean.csv")
        names = d[
            d.is_primary_entry & d.commonName.isin(names) & (d.M_chirp > 0)
        ].commonName.tolist()
        assert len(names) == 104
    with ProcessPoolExecutor(5) as pool:
        jobs = [pool.submit(one, n) for n in names]
        for j in jobs:
            j.result()
