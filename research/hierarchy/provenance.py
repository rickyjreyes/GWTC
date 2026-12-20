"""Hash decoded PE columns, verify release indexes against archived references."""

import json, sys, hashlib
from pathlib import Path
import requests
from run import names, sha, H, V
import numpy as np


def get(url):
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    return r.content


def md5(x):
    return "md5:" + hashlib.md5(x).hexdigest()


manifest = dict(
    records={},
    posterior=[],
    integrity="Full injection MD5. PE is range read only. Expected file MD5 compared between indexes, not verified against all bytes. SHA256 on decoded columns ordered source chirp, q, z.",
)
files = {}
for num in [20348005, 20348006, 24406113, 22286580]:
    idx = (
        Path(sys.argv[1]) / f"{num}.json"
        if num in (20348005, 20348006)
        else V / f"data/raw/zenodo/record_{num}.json"
    )
    record = json.loads(idx.read_bytes())
    url = f"https://zenodo.org/api/records/{num}"
    fresh = json.loads(get(url))
    pairs = lambda d: {e["key"]: e["checksum"] for e in d["files"]}
    assert pairs(fresh) == pairs(record)
    manifest["records"][num] = dict(
        url=url, index_sha256=sha(idx), title=record["metadata"]["title"]
    )
    files.update({x["key"]: x for x in record["files"]})
    if num == 22286580:
        m = record["files"][0]
        assert md5(get(m["links"]["self"])) == m["checksum"]
        manifest["selection"] = m
        manifest["injections"] = record["files"][2]
with open(sys.argv[3], "rb") as fd:
    assert (
        "md5:" + hashlib.file_digest(fd, "md5").hexdigest()
        == manifest["injections"]["checksum"]
    )
with open(sys.argv[3], "rb") as fd:
    manifest["injection_sha256"] = hashlib.file_digest(fd, "sha256").hexdigest()
for train in [True, False]:
    for n in names(train):
        file = next(
            v
            for key, v in files.items()
            if "-" + n + "-" in key and key.endswith("PEDataRelease.hdf5")
        )
        p = Path(sys.argv[1 if train else 2]) / (n + ".npz")
        with np.load(p) as data:
            s = hashlib.sha256()
            for k in ["chirp_mass_source", "mass_ratio", "redshift"]:
                s.update(data[k].astype("<f8").tobytes())
            manifest["posterior"].append(
                dict(
                    name=n,
                    source=file["links"]["self"],
                    expected=file["checksum"],
                    count=len(data[k]),
                    decoded_sha256=s.hexdigest(),
                )
            )
manifest["model"] = dict(
    source="https://arxiv.org/pdf/2111.03634",
    sha256="3e616e77962260040e3def02a4d7aac3152ee62a76fa8d5a8262b64b34c96ed9",
)
(H / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
