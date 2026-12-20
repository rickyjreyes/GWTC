"""Reduced mass-redshift hierarchy. Diagnostic only until prior and selection audit."""

import itertools, json, hashlib
from pathlib import Path
import numpy as np
from scipy.special import expit, logsumexp
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid

V = Path("validation/GWTC6_20261217")
F = json.loads(
    (V / "frozen_inputs/tables/gwtc_v4_frozen_structured_null.json").read_bytes()
)["fixed_mode"]
families = ["PLPeak", "multi", "spline"]
links = ["null", "exp", "linear"]
grid = list(itertools.product([2.0, 3.5], [0.0, 2.0], [0.0, 2.5], [0.02, 0.1]))


def modulation(mc):
    g = F["amplitude"] * np.cos(F["k"] * np.log(mc) - F["phase_atan2_b_a"])
    return np.array([np.ones_like(g), np.exp(g), 1 + g])


def taper(m):
    t = np.clip((m - 3.0) / 4, 1e-10, 1 - 1e-10)
    return expit(1 / (1 - t) - 1 / t)


def primary(m, family, alpha, w):
    p = (1 - alpha) * m ** (-alpha) / (90 ** (1 - alpha) - 3 ** (1 - alpha)) * (m <= 90)

    def peak(mu, width):
        return np.exp(-0.5 * ((m - mu) / width) ** 2) / (np.sqrt(2 * np.pi) * width)

    if family == "PLPeak":
        p = (1 - w) * p + w * peak(34, 5)
    elif family == "multi":
        p = (1 - w) * p + w * (peak(10, 1.5) + peak(34, 5)) / 2
    elif family == "spline":
        knots = [3, 7, 10, 16, 24, 35, 55, 90]
        p *= np.exp(
            CubicSpline(np.log(knots), [0, 0, 0.6, -0.2, 0, 1, 0, 0])(
                np.log(np.clip(m, 3, 90))
            )
            * w
            * 10
        )
    else:
        raise ValueError(family)
    return p * taper(m) * (m <= 120)


def mass_law(m, q, family, alpha, beta, w, mixed):
    x = np.linspace(3, 120, 8193)
    norm = np.trapezoid(primary(x, family, alpha, w), x)
    # integral in secondary mass, transformed back to q
    integ = cumulative_trapezoid(taper(x) * x**beta, x, initial=0)
    denom = np.interp(m, x, integ) / m ** (1 + beta)
    bbh = (
        primary(m, family, alpha, w)
        / norm
        * q**beta
        * taper(m * q)
        / np.maximum(denom, 1e-50)
    )
    if not mixed:
        return bbh
    # Separate low-mass stress component uniform in component masses
    low = ((m >= 2.5) & (m <= 15) & (m * q >= 1) & (m * q <= 2.5)) * m / (12.5 * 1.5)
    return 0.99 * bbh + 0.01 * low


def coords(mc, q):
    return mc * (1 + q) ** 0.2 / q**0.6


def reduce(m, q, z, family, base, idx, mixed=True):
    # base contains measure conversion and proposal correction
    mc = m * q**0.6 / (1 + q) ** 0.2
    mods = modulation(mc)
    totals = []
    ess = []
    for alpha, beta, rate, w in grid:
        wt = mass_law(m, q, family, alpha, beta, w, mixed) * base * (1 + z) ** rate
        arr = mods * wt
        s = np.add.reduceat(arr, idx, axis=1)
        sq = np.add.reduceat(arr**2, idx, axis=1)
        totals.append(s)
        ess.append(s**2 / np.maximum(sq, 1e-250))
    return np.array(totals).transpose(1, 0, 2), np.array(ess).transpose(1, 0, 2)


def event_arrays(events):
    sizes = [len(p["mass_ratio"]) for p in events]
    m, q, z = [
        np.concatenate([p[key] for p in events])
        for key in ("chirp_mass_source", "mass_ratio", "redshift")
    ]
    if not (
        np.all((q > 0) & (q <= 1) & (z > 0) & (m > 0)) and np.isfinite(m + q + z).all()
    ):
        raise ValueError("PE support")
    m = coords(m, q)
    # assumed uniform detector component masses and constant source rate
    return m, q, z, 1 / (m * (1 + z) ** 2), np.cumsum([0] + sizes[:-1])


def injections(path):
    import h5py

    meta = json.loads((V / "data/raw/zenodo/record_22286580.json").read_bytes())[
        "files"
    ][2]
    with open(path, "rb") as fd:
        if "md5:" + hashlib.file_digest(fd, "md5").hexdigest() != meta["checksum"]:
            raise ValueError("injection digest")
    with h5py.File(path) as f:
        d = f["events"]
        for i in range(0, len(d), 100000):
            a = d[i : i + 100000]
            keep = np.logical_or.reduce(
                [a[t + "_p_astro"] >= 0.5 for t in ("gstlal", "mbta", "cwb-bbh")]
            )
            keep &= np.logical_or.reduce(
                [a[t + "_far"] < 1 for t in ("gstlal", "mbta", "cwb-bbh", "pycbc")]
            )
            a = a[keep]
            yield np.array(
                [
                    a["time_geocenter"],
                    a["mass1_source"],
                    a["q"],
                    a["z"],
                    a["weights"]
                    * np.exp(
                        -a["lnpdraw_mass1_source"]
                        - a["lnpdraw_mass2_source_GIVEN_mass1_source"]
                        - a["lnpdraw_z"]
                    ),
                ]
            )


def campaign(rows, train):
    t, m, q, z, inv = rows
    sel = (
        (t >= 1396796418) & (t < 1422118818)
        if train
        else (t >= 1422118818) & (t < 1447516818)
    )
    m, q, z, inv = m[sel], q[sel], z[sel], inv[sel]
    zz = np.linspace(0, max(z.max(), 1), 10001)
    E = lambda z: np.sqrt(0.3089 * (1 + z) ** 3 + 0.6911)
    r = np.interp(z, zz, cumulative_trapezoid(1 / E(zz), zz, initial=0))
    return m, q, z, inv * r * r / (E(z) * (1 + z) * m), [0]


def terms(events, inj, family):
    s, e = reduce(*events[:3], family, *events[3:])
    a, b = reduce(*inj[:3], family, *inj[3:])
    if not np.all(np.isfinite(s)) or not np.all(s > 0) or not np.all(a > 0):
        raise ValueError("zero support")
    # all model-dependent normalizers cancel between posterior and recovered integrals
    return np.log(s) - np.log(a), e, b


def freeze(l):
    v = l.sum(axis=2)
    return v - logsumexp(v, axis=1, keepdims=True)


def predictive(l, logw):
    joint = l.sum(axis=2) + logw
    v = logsumexp(joint, axis=1)
    leave = logsumexp(joint[:, :, None] - l, axis=1)
    return 2 * (v - v[0]), 2 * (leave - leave[0])
