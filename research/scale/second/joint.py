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
                with np.load(V / "results/gwtc6_pe_chirp_mass_source.npz") as ref:
                    np.testing.assert_allclose(
                        vals["chirp_mass_source"], ref[n], rtol=1e-6
                    )
                np.savez(path, **vals)
                print(n, "ok", flush=True)
    except Exception as err:
        print(n, str(err)[:140], flush=True)
        raise


files = json.loads((V / "data/raw/zenodo/record_24406113.json").read_text())["files"]
names = json.loads((V / "results/gwtc6_included_events.json").read_text())["names"]
if __name__ == "__main__":
    Path(sys.argv[1]).mkdir(exist_ok=True)
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(one, names))
