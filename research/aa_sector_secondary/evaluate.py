"""Evaluate the preregistered AA-sector secondary-transition test (protocol.json).

Run from the repository root:  python3 research/aa_sector_secondary/evaluate.py
Refuses to run if protocol.json or the data table differ from their pinned hashes.
"""

import hashlib
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import wct_gwtc_lib as L  # noqa: E402

PROTOCOL_SHA256 = "8013970beed6b317c67624d8c8fffdae7e2dd4f2afc5d8b990ce07bed6349330"


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def sector_transition_ks(sa, sb, exclude_ground=True, nmax=40):
    lv = sorted({(2 * a + sa) ** 2 + 2 * (2 * b + sb) ** 2 for a in range(-nmax, nmax) for b in range(-nmax, nmax)} - {0})[:4]
    ks = {}
    for i, x in enumerate(lv):
        for y in lv[i + 1:]:
            if exclude_ground and (x, y) == (lv[0], lv[1]):
                continue
            ks[f"{x}->{y}"] = 4 * math.pi / math.log(y / x)
    return ks


def main():
    ppath = os.path.join(HERE, "protocol.json")
    assert sha(ppath) == PROTOCOL_SHA256, "protocol.json changed"
    P = json.load(open(ppath))
    tpath = os.path.join(ROOT, P["data"]["table"])
    assert sha(tpath) == P["data"]["table_sha256"], "data table changed"

    df = L.select_subset(L.load_clean_table(tpath), cumulative=True, p_astro_min=0.5)
    z = L.get_variable_values(df, "M_chirp")
    field = L.build_density_field(z, bin_count=P["model"]["bins"])
    nyq = L.nyquist_k(field)
    freqs = P["frequencies"]
    assert all(k < 0.95 * nyq for k in freqs.values()), "frozen frequency above 0.95 Nyquist"
    aa = sector_transition_ks(1, 1)
    assert all(abs(aa[n] - k) < 1e-12 for n, k in freqs.items()), "frozen k differ from AA levels"
    deg = 7

    mu0 = L.fit_baseline(field, degree=deg)

    def T(counts, mu, ks):
        return float(sum(L.delta_d_at_k(counts, field.centers, mu, k) for k in ks))

    per = {name: L.delta_d_at_k(field.counts, field.centers, mu0, k) for name, k in freqs.items()}
    t_obs = float(sum(per.values()))

    # Null A: parametric Poisson bootstrap.
    rng = np.random.default_rng(20261223)
    Xb = L.polynomial_design(field.centers, deg)
    tA = np.empty(10000)
    for j in range(tA.size):
        y = rng.poisson(mu0).astype(float)
        _, mu_j = L.fit_poisson_glm(y, Xb)
        tA[j] = T(y, mu_j, freqs.values())
    pA = (1 + int(np.sum(tA >= t_obs))) / (1 + tA.size)

    # Null B: random frequency 4-tuples on the observed data.
    rng = np.random.default_rng(20261224)
    lo, hi = 4.5, 0.95 * nyq
    tB = np.empty(10000)
    for j in range(tB.size):
        ks = []
        while len(ks) < 4:
            k = math.exp(rng.uniform(math.log(lo), math.log(hi)))
            if abs(k - 9.7) >= 1.0:
                ks.append(k)
        tB[j] = T(field.counts, mu0, ks)
    pB = (1 + int(np.sum(tB >= t_obs))) / (1 + tB.size)

    verdict = "SUPPORT" if (pA < 0.05 and pB < 0.05) else "NO_SUPPORT"

    # Descriptive only.
    from scipy.stats import chi2
    desc = {"per_frequency": {n: {"k": freqs[n], "delta_D": per[n], "local_p_chi2_2": float(chi2.sf(max(per[n], 0), 2))} for n in freqs},
            "primary_3_11": L.delta_d_at_k(field.counts, field.centers, mu0, 4 * math.pi / math.log(11 / 3)),
            "other_sectors": {}}
    for name, (sa, sb) in {"PP": (0, 0), "AP": (1, 0), "PA": (0, 1)}.items():
        ks = {t: k for t, k in sector_transition_ks(sa, sb).items() if lo <= k < hi and abs(k - 9.7) >= 1.0}
        desc["other_sectors"][name] = {"ks": ks, "T": T(field.counts, mu0, ks.values()),
                                       "n_k": len(ks)}

    out = {"protocol_sha256": PROTOCOL_SHA256, "n_events": int(z.size), "bins": field.bin_count,
           "ell_range": [field.ell_min, field.ell_max], "nyquist_k": nyq,
           "T_obs": t_obs, "p_A_poisson": pA, "p_B_look_elsewhere": pB,
           "null_A_quantiles": np.quantile(tA, [0.5, 0.95, 0.99]).tolist(),
           "null_B_quantiles": np.quantile(tB, [0.5, 0.95, 0.99]).tolist(),
           "verdict": verdict, "descriptive": desc}
    with open(os.path.join(HERE, "result.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in ("n_events", "T_obs", "p_A_poisson", "p_B_look_elsewhere", "verdict")}, indent=1))


if __name__ == "__main__":
    main()
