"""Verified range assembly for the official O4 injection table."""

import hashlib, json, os, sys, time, requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

meta = json.loads(
    Path("validation/GWTC6_20261217/data/raw/zenodo/record_22286580.json").read_bytes()
)["files"][2]
path = Path(sys.argv[1])
block = 16 * 1024**2


def fetch(i):
    j = min(meta["size"], i + block) - 1
    p = path.with_suffix("." + str(i))
    if p.exists() and p.stat().st_size == j - i + 1:
        return p
    for attempt in range(6):
        try:
            with requests.get(
                meta["links"]["self"],
                headers={"Range": f"bytes={i}-{j}"},
                timeout=90,
                stream=True,
            ) as r:
                if (
                    r.status_code != 206
                    or r.headers.get("Content-Range") != f"bytes {i}-{j}/{meta['size']}"
                ):
                    raise ValueError(r.status_code)
                p.write_bytes(r.content)
                if p.stat().st_size == j - i + 1:
                    return p
        except (requests.RequestException, ValueError) as e:
            print(e, flush=True)
            time.sleep(2**attempt)
    raise IOError(i)


if not path.exists():
    with ThreadPoolExecutor(4) as pool, path.with_suffix(".part").open("wb") as out:
        for part in pool.map(fetch, range(0, meta["size"], block)):
            out.write(part.read_bytes())
    path.with_suffix(".part").rename(path)
with path.open("rb") as stream:
    actual = "md5:" + hashlib.file_digest(stream, "md5").hexdigest()
if actual != meta["checksum"]:
    raise ValueError(actual)
print(actual)
