#!/usr/bin/env python3
"""Extract official GWTC-6.0 posterior samples of chirp_mass_source by HTTP
range reads of the Zenodo PE HDF5 files (no full 48 GB download).

Analysis label rule (declared in PRE_EVALUATION_LOCK.md before evaluation):
'C00:Mixed' if present, else the first label starting 'C00:', else the first
label that has posterior_samples. Writes an .npz (one array per event) plus a
JSON receipt with file md5 (from the Zenodo record), label used and sample count.
Computes no residual statistic.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import h5py
import numpy as np
import requests

BLOCK = 4 * 1024 * 1024


class HTTPRangeFile:
    """Minimal read-only, block-cached file object over HTTP Range requests."""

    def __init__(self, url, size, session):
        self.url, self.size, self.s, self.pos, self.cache, self.fetched = url, size, session, 0, {}, 0

    def _block(self, i):
        if i not in self.cache:
            lo = i * BLOCK; hi = min(self.size, lo + BLOCK) - 1
            for attempt in range(6):
                try:
                    r = self.s.get(self.url, headers={"Range": f"bytes={lo}-{hi}"}, timeout=120)
                    if r.status_code == 206 and len(r.content) == hi - lo + 1:
                        break
                    raise IOError(f"HTTP {r.status_code} len {len(r.content)}")
                except Exception:  # noqa: BLE001
                    if attempt == 5:
                        raise
                    time.sleep(2 ** attempt)
            self.cache[i] = r.content; self.fetched += len(r.content)
        return self.cache[i]

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = max(0, min(n, self.size - self.pos))
        out = bytearray()
        while n > 0:
            i, off = divmod(self.pos, BLOCK)
            chunk = self._block(i)[off:off + n]
            out += chunk; self.pos += len(chunk); n -= len(chunk)
        return bytes(out)

    def readinto(self, b):
        data = self.read(len(b)); b[:len(data)] = data; return len(data)

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def tell(self):
        return self.pos

    def seekable(self):
        return True

    def readable(self):
        return True


def pick_label(f):
    labels = [k for k in f.keys() if isinstance(f[k], h5py.Group) and "posterior_samples" in f[k]]
    if "C00:Mixed" in labels:
        return "C00:Mixed", labels
    c00 = [k for k in labels if k.startswith("C00:")]
    return (c00[0] if c00 else labels[0]), labels


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--record", required=True, type=Path)
    ap.add_argument("--events-json", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--probe", action="store_true")
    a = ap.parse_args()
    rec = json.loads(a.record.read_text())
    names = json.loads(a.events_json.read_text())["names"]
    files = {x["key"]: x for x in rec["files"]}
    s = requests.Session()
    s.headers["User-Agent"] = "gwtc-validation-range-reader/1.0"
    s.verify = os.environ.get("REQUESTS_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
    samples, receipts = {}, []
    receipt_path = a.out.with_suffix(".receipts.json")
    if a.out.exists() and receipt_path.exists():
        samples = dict(np.load(a.out)); receipts = json.loads(receipt_path.read_text())
    for n in names:
        if n in samples:
            continue
        key = [k for k in files if f"-{n}-" in k and k.endswith("PEDataRelease.hdf5")]
        if not key:
            receipts.append(dict(event=n, status="NO_PE_FILE_IN_RECORD")); continue
        meta = files[key[0]]
        fo = HTTPRangeFile(meta["links"]["self"], int(meta["size"]), s)
        with h5py.File(fo, "r") as f:
            label, labels = pick_label(f)
            ps = f[label]["posterior_samples"]
            if a.probe:
                print(n, labels, type(ps), getattr(ps, "dtype", None) and ps.dtype.names[:20], ps.shape if hasattr(ps, "shape") else list(ps.keys())[:20])
                print("bytes fetched", fo.fetched); return
            x = np.asarray(ps["chirp_mass_source"], float) if isinstance(ps, h5py.Dataset) else np.asarray(ps["chirp_mass_source"][()], float)
        x = x[np.isfinite(x) & (x > 0)]
        samples[n] = x
        receipts.append(dict(event=n, status="OK", file=key[0], zenodo_checksum=meta["checksum"],
                             label=label, n_labels=len(labels), n_samples=int(x.size),
                             median=float(np.median(x)), bytes_range_read=fo.fetched))
        print(n, label, x.size, round(float(np.median(x)), 3), f"{fo.fetched/1e6:.1f}MB", flush=True)
        np.savez_compressed(a.out, **samples)
        receipt_path.write_text(json.dumps(receipts, indent=1))
    np.savez_compressed(a.out, **samples)
    receipt_path.write_text(json.dumps(receipts, indent=1))


if __name__ == "__main__":
    main()
