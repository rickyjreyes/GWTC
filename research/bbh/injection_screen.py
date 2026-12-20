"""Count archived O4 recoveries and check proposal fields. No likelihood or simulation."""

import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "hierarchy"))
from campaign_audit import WINDOWS, PIPE, spin_ratio


def inspect(path):
    meta = json.loads((HERE.parent / "hierarchy/provenance.json").read_bytes())
    with path.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if sha != meta["injection_sha256"]:
        raise ValueError("O4 injection SHA-256")
    groups = [
        dict(
            stored=0,
            far_below_quarter=0,
            no_visible_pastro=0,
            pycbc_only_far_no_visible_pastro=0,
            positive_iso_ratio=0,
        )
        for _ in WINDOWS
    ]
    with h5py.File(path) as f:
        table = f["events"]
        fields = table.dtype.names
        result = dict(
            sha256=sha,
            rows=len(table),
            fields=len(fields),
            datasets=list(f),
            astro_fields=sorted(k for k in fields if k.endswith("_p_astro")),
            searches=PIPE,
            windows=dict(zip(["O4b", "O4c"], groups)),
        )
        if (
            set(f) != {"events"}
            or set(f.attrs["searches"]) != set(PIPE)
            or "pycbc_p_astro" in fields
        ):
            raise ValueError("changed campaign")
        for offset in range(0, len(table), 100000):
            d = table[offset : offset + 100000]
            far = np.array([d[s + "_far"] < 0.25 for s in PIPE])
            visible = np.logical_or.reduce(
                [d[s + "_p_astro"] >= 0.5 for s in PIPE if s != "pycbc"]
            )
            for (lo, hi), group in zip(WINDOWS, groups):
                valid = (d["time_geocenter"] >= lo) & (d["time_geocenter"] < hi)
                chosen = valid & far.any(axis=0)
                ambiguous = chosen & ~visible
                group["stored"] += int(valid.sum())
                group["far_below_quarter"] += int(chosen.sum())
                group["no_visible_pastro"] += int(ambiguous.sum())
                group["pycbc_only_far_no_visible_pastro"] += int(
                    (
                        ambiguous & far[PIPE.index("pycbc")] & (far.sum(axis=0) == 1)
                    ).sum()
                )
                rec = d[chosen]
                for k in (
                    "lnpdraw_z",
                    "lnpdraw_mass1_source",
                    "lnpdraw_mass2_source_GIVEN_mass1_source",
                    "weights",
                ):
                    if not np.isfinite(rec[k]).all():
                        raise ValueError(k)
                group["positive_iso_ratio"] += int((spin_ratio(rec) > 0).sum())
    return result


if __name__ == "__main__":
    print(json.dumps(inspect(Path(sys.argv[1])), indent=2))
