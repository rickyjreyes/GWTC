import sys, requests, h5py, json

sys.path.insert(0, "validation/GWTC6_20261217/scripts")
import extract_pe_chirp_mass as pe

meta = json.load(
    open("validation/GWTC6_20261217/data/raw/zenodo/record_22286580.json")
)["files"][2]
fo = pe.HTTPRangeFile(meta["links"]["self"], meta["size"], requests.Session())
with h5py.File(fo, "r") as f:
    a = f["events"]
    dtype = a.dtype
    start = a.id.get_offset()
    n = len(a)
assert start and n == 4404136
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def download(i):
    lo = start + i * dtype.itemsize
    hi = lo + 2048 * dtype.itemsize - 1
    with requests.get(
        meta["links"]["self"],
        headers={"Range": f"bytes={lo}-{hi}"},
        timeout=90,
        stream=True,
    ) as r:
        assert (
            r.status_code == 206
            and r.headers["Content-Range"] == f"bytes {lo}-{hi}/{meta['size']}"
        ), (r.status_code, r.headers.get("Content-Range"), lo, hi)
        return np.frombuffer(r.content, dtype=dtype, count=2048)


def get(i):
    import time

    for trial in range(5):
        try:
            return download(int(i))
        except (AssertionError, requests.RequestException) as err:
            print(err, flush=True)
            if trial == 4:
                raise
            time.sleep(2**trial)


with ThreadPoolExecutor(2) as pool:
    d = np.concatenate(list(pool.map(get, np.linspace(0, n - 2048, 24, dtype=int))))
t = d["time_geocenter"]
q = d["mass2_source"] / d["mass1_source"]
m = (d["mass1_source"] + d["mass2_source"]) * d["eta"] ** 0.6
found = np.any(
    [d[x + "_p_astro"] >= 0.5 for x in ["gstlal", "mbta", "cwb-bbh"]], axis=0
)
far = np.any(
    [d[x + "_far"] < 1 for x in ["gstlal", "mbta", "cwb-bbh", "pycbc"]], axis=0
)
for era in [t < 1422118818, t >= 1422118818]:
    for group in [q <= 0.5, q > 0.5]:
        ix = era & group
        print(
            "stored, p, p and far",
            ix.sum(),
            (ix & found).sum(),
            (ix & found & far).sum(),
        )
np.savez(sys.argv[1], t=t, q=q, m=m, found=found, far=far)
# Diagnostic only: observed change in log selection ratio for a tilted
# stored-injection reference, not the intrinsic merger population.
f = json.load(
    open(
        "validation/GWTC6_20261217/frozen_inputs/tables/gwtc_v4_frozen_structured_null.json"
    )
)["fixed_mode"]
phase = f["k"] * np.log(m)
tilt = np.exp(f["a_cos"] * np.cos(phase) + f["b_sin"] * np.sin(phase))
for era in [t < 1422118818, t >= 1422118818]:
    for det in [found, found & far]:
        print(
            "stored-reference log efficiency ratio",
            np.log(tilt[era & det].mean() / tilt[era].mean()),
        )
