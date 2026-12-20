"""O4 released search-response and spin-proposal audit. No PE simulation."""

import hashlib, json, sys
from pathlib import Path
import h5py
import numpy as np
from history_audit import inputs, H

WINDOWS = [(1396796418, 1422118818), (1422118818, 1447516818)]
PIPE = ["cwb-bbh", "gstlal", "mbta", "pycbc"]


def spin_ratio(a):
    """p_iso / p_draw in magnitude, polar angle and azimuth, for both spins."""
    w = np.ones(len(a))
    for i in ("spin1_", "spin2_"):
        logq = sum(
            a["lnpdraw_" + i + k]
            for k in ("magnitude", "polar_angle", "azimuthal_angle")
        )
        w *= np.where(
            a[i + "magnitude"] <= 0.99,
            np.sin(a[i + "polar_angle"]) * np.exp(-logq) / (0.99 * 4 * np.pi),
            0.0,
        )
    if not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("spin proposal")
    return w


def extract(path, output):
    _, _, meta = inputs()
    h = hashlib.sha256()
    md = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024**2), b""):
            h.update(chunk)
            md.update(chunk)
    if (
        h.hexdigest() != meta["injection_sha256"]
        or "md5:" + md.hexdigest() != meta["injections"]["checksum"]
    ):
        raise ValueError("injection digest")
    records = [[], []]
    unknown = [[], []]
    summary = []
    with h5py.File(path) as f:
        events = f["events"]
        if "pycbc_p_astro" in events.dtype.names or set(f) != {"events"}:
            raise ValueError("unexpected schema")
        receipt = dict(
            sha256=h.hexdigest(),
            stored=len(events),
            total_generated=int(f.attrs["total_generated"]),
            pe_output=False,
            pycbc_p_astro=False,
        )
        for begin, end in WINDOWS:
            summary.append(
                dict(
                    begin=begin,
                    end=end,
                    stored=0,
                    far=0,
                    proxy=0,
                    far_pycbc_no_visible_pastro=0,
                )
            )
        for i in range(0, len(events), 100000):
            a = events[i : i + 100000]
            astro = np.logical_or.reduce([a[k + "_p_astro"] >= 0.5 for k in PIPE[:-1]])
            far = np.logical_or.reduce([a[k + "_far"] < 1 for k in PIPE])
            for j, (begin, end) in enumerate(WINDOWS):
                mask = (a["time_geocenter"] >= begin) & (a["time_geocenter"] < end)
                summary[j]["stored"] += int(mask.sum())
                summary[j]["far"] += int((mask & far).sum())
                summary[j]["far_pycbc_no_visible_pastro"] += int(
                    (mask & far & (~astro) & (a["pycbc_far"] < 1)).sum()
                )
                for tested, destination in [(astro, records), (~astro, unknown)]:
                    b = a[mask & far & tested]
                    if not len(b):
                        continue
                    inv = b["weights"] * np.exp(
                        -b["lnpdraw_mass1_source"]
                        - b["lnpdraw_mass2_source_GIVEN_mass1_source"]
                        - b["lnpdraw_z"]
                    )
                    destination[j].append(
                        np.array(
                            [
                                b["time_geocenter"],
                                b["mass1_source"],
                                b["q"],
                                b["z"],
                                inv,
                                spin_ratio(b),
                            ]
                        )
                    )
                summary[j]["proxy"] += int((mask & far & astro).sum())
    output.mkdir(parents=True, exist_ok=True)
    for j in range(2):
        arr = np.concatenate(records[j], axis=1)
        other = output / f"unknown{j}.npy"
        np.save(other, np.concatenate(unknown[j], axis=1))
        summary[j]["unknown_sha256"] = hashlib.sha256(other.read_bytes()).hexdigest()
        p = output / f"o4{j}.npy"
        np.save(p, arr)
        summary[j]["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
        summary[j]["zero_spin_weight"] = int((arr[5] == 0).sum())
        summary[j]["spin_ratio_quantiles"] = np.quantile(
            arr[5], [0, 0.5, 0.99, 1]
        ).tolist()
    receipt["windows"] = summary
    (H / "campaign.json").write_text(
        json.dumps(receipt, indent=2, allow_nan=False) + "\n"
    )
    print(receipt)


if __name__ == "__main__":
    extract(Path(sys.argv[1]), Path(sys.argv[2]))
