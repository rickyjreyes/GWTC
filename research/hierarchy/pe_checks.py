"""Audit selected analytic priors and support of each retained posterior."""

import hashlib, json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
from history_audit import inputs, H
from audit_pe import SPINS, verify, digest
import model
from scipy.integrate import cumulative_trapezoid


def planck15_lal(z):
    # Flat Planck15_LAL convention, luminosity distance in Mpc.
    zz = np.linspace(0, max(z.max(), 1), 20001)
    chi = cumulative_trapezoid(
        1 / np.sqrt(0.3065 * (1 + zz) ** 3 + 0.6935), zz, initial=0
    )
    return (1 + z) * 299792.458 / 67.90 * np.interp(z, zz, chi)


def form(d, k):
    return d.get(k, [""])[0]


def bounds(d, k):
    m = re.search(r"minimum=([^,]+), maximum=([^,]+),", form(d, k))
    return tuple(map(float, m.groups())) if m else (np.nan, np.nan)


def audit(m, r, s):
    if (
        r["name"] != m["name"]
        or r["spin_fields"] != SPINS
        or digest(s, SPINS) != r["spin_sha256"]
    ):
        raise ValueError("missing or altered spins " + m["name"])
    verify(s, m)
    prior = r["priors"][r["label"]]
    out = dict(
        name=r["name"],
        label=r["label"],
        draws=m["count"],
        spin_sha256=r["spin_sha256"],
        prior_sha256=hashlib.sha256(
            json.dumps(prior, sort_keys=True).encode()
        ).hexdigest(),
    )
    for k in ("chirp_mass", "mass_ratio", "mass_1", "mass_2", "luminosity_distance"):
        out[k + "_min"], out[k + "_max"] = bounds(prior, k)
    ok = all(
        form(prior, k).startswith("bilby.gw.prior." + kind + "(")
        for k, kind in [
            ("chirp_mass", "UniformInComponentsChirpMass"),
            ("mass_ratio", "UniformInComponentsMassRatio"),
            ("luminosity_distance", "UniformSourceFrame"),
        ]
    )
    out["component_source_prior"] = (
        ok
        and "Planck15_LAL" in form(prior, "luminosity_distance")
        and "equal_mass=False" in form(prior, "mass_ratio")
    )
    iso = all(
        form(prior, k).startswith(typ + "(") and np.allclose(bounds(prior, k), [0, end])
        for k, typ, end in [(k, "Uniform", 0.99) for k in SPINS[:2]]
        + [(k, "Sine", np.pi) for k in SPINS[2:]]
        + [(k, "Uniform", 2 * np.pi) for k in ("phi_jl", "phi_12")]
    )
    aligned = all("AlignedSpin(" in form(prior, k) for k in ["chi_1", "chi_2"])
    out["spin_prior"] = (
        "isotropic_099" if iso else "aligned" if aligned else "unverified"
    )
    q = s["mass_ratio"]
    mc = s["chirp_mass_source"] * (1 + s["redshift"])
    m1 = model.coords(mc, q)
    invalid = np.zeros(len(q), dtype=bool)
    out["absent_component_constraints"] = ",".join(
        k for k in ("mass_1", "mass_2") if k not in prior
    )
    for k, v in [
        ("mass_ratio", q),
        ("chirp_mass", mc),
        ("mass_1", m1),
        ("mass_2", m1 * q),
    ]:
        if k in ("mass_1", "mass_2") and k not in prior:
            continue
        lo, hi = bounds(prior, k)
        invalid |= ~((v >= lo - 1e-6) & (v <= hi + 1e-6))
    out["outside_mass_bounds"] = int(invalid.sum())
    dl = planck15_lal(s["redshift"])
    lo, hi = bounds(prior, "luminosity_distance")
    out["outside_inferred_distance"] = int(
        (~((dl >= lo - 1e-4) & (dl <= hi + 1e-4))).sum()
    )
    for i in ("1", "2"):
        a = s["a_" + i]
        tilt = s["tilt_" + i]
        if aligned:
            # The first bounded distribution inside AlignedSpin is the magnitude prior.
            out["max_spin_" + i] = bounds(prior, "chi_" + i)[1]
        else:
            out["max_spin_" + i] = bounds(prior, "a_" + i)[1]
        invalid |= ~(
            (a >= 0)
            & (a <= out["max_spin_" + i] + 1e-6)
            & (tilt >= 0)
            & (tilt <= np.pi + 1e-6)
        )
    out["off_axis_draws"] = int(
        ((np.sin(s["tilt_1"]) > 1e-8) | (np.sin(s["tilt_2"]) > 1e-8)).sum()
    )
    out["outside_mass_or_spin"] = int(invalid.sum())
    out["max_secondary_source"] = np.max(m1 * q / (1 + s["redshift"]))
    return out


def load(folder, meta):
    stats = []
    events = []
    for m in meta["posterior"]:
        name = m["name"]
        r = json.loads((folder / (name + ".json")).read_bytes())
        with np.load(folder / (name + ".npz"), allow_pickle=False) as p:
            s = dict(p)
        stats.append(audit(m, r, s))
        events.append({k: v for k, v in s.items() if k not in SPINS})
    return pd.DataFrame(stats), events


if __name__ == "__main__":
    stats, _ = load(Path(sys.argv[1]), inputs()[2])
    print(stats.groupby(["label", "component_source_prior", "spin_prior"]).size())
    print(stats[["outside_mass_bounds", "outside_mass_or_spin"]].sum())
    stats.to_csv(H / "event_priors.csv", index=False)
