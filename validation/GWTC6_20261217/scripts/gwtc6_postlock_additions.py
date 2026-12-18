#!/usr/bin/env python3
"""POST-LOCK additions, written AFTER the primary GWTC-6.0 result was known.
They were NOT pre-declared and are reported only as context. They cannot change
the primary verdict. The frozen mode, KDE, null and threshold are unchanged.

A. Missing-at-null: the 33 eligible events without source-frame mass are given
   values drawn from the frozen V3 KDE (that is, they carry no signal). The
   N=100 statistic is then recomputed against an N=100 null.
B. Jackknife influence: leave-one-out statistic and p for each of the 67 events,
   and the number of top-contributing events whose removal lifts p above 0.05.
C. Non-prospective pooled context: the GWTC-5 holdout (104, already inspected)
   and GWTC-6.0 (67), with a null of N=171. GWTC-5 was inspected before the
   freeze, so this pooled number is descriptive only.
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from gwtc_unbinned_kde import fixed_log_likelihood_ratio, fixed_model_null, sample_gaussian_kde  # noqa: E402

V = Path(__file__).resolve().parents[1]
v3 = json.loads((V / "frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json").read_text())
v4 = json.loads((V / "frozen_inputs/tables/gwtc_v4_frozen_structured_null.json").read_text())
C = np.asarray(v3["train_ell"]); h = v3["selected_bandwidth"]
f = v4["fixed_mode"]; k, a, b, Z = f["k"], f["a_cos"], f["b_sin"], f["normalizer_Z"]
T = lambda x: fixed_log_likelihood_ratio(x, k, a, b, Z)  # noqa: E731
nullN = lambda n: fixed_model_null(kde_centers=C, bandwidth=h, n_events=n, k=k, a=a, b=b,  # noqa: E731
                                   normalizer=Z, null_n=10000, seed=20261014)
P = lambda null, t: float((1 + np.sum(null >= t)) / (1 + null.size))  # noqa: E731

ev = json.loads((V / "results/gwtc6_included_events.json").read_text())
ell = np.log(np.asarray(ev["M_chirp"], float)); names = ev["names"]; N = ell.size
obs = T(ell); out = {"note": __doc__.strip().splitlines()[0]}

# A
null100 = nullN(100); rng = np.random.default_rng(31337)
st = np.array([T(np.concatenate([ell, sample_gaussian_kde(rng, C, h, 33)])) for _ in range(2000)])
ps = np.array([P(null100, s) for s in st])
out["A_missing_at_null_N100"] = dict(realizations=2000, stat_median=float(np.median(st)),
                                     p_median=float(np.median(ps)), frac_p_lt_0p05=float(np.mean((ps < 0.05) & (st > 0))))

# B
null66 = nullN(N - 1)
contrib = 2 * (a * np.cos(k * ell) + b * np.sin(k * ell) - np.log(Z))
loo = np.array([P(null66, obs - contrib[i]) for i in range(N)])
order = np.argsort(contrib)[::-1]
removed, m = [], None
for j in range(1, 25):
    keep = np.setdiff1d(np.arange(N), order[:j])
    pj = P(nullN(keep.size), T(ell[keep]))
    removed.append(dict(n_removed=j, p=pj))
    if pj >= 0.05 and m is None:
        m = j; break
out["B_jackknife"] = dict(loo_p_max=float(loo.max()), loo_p_min=float(loo.min()),
                          loo_event_with_max_p=names[int(loo.argmax())],
                          n_positive_contributions=int(np.sum(contrib > 0)), n_events=N,
                          top_contributors=[dict(event=names[i], contribution=float(contrib[i])) for i in order[:5]],
                          min_top_events_removed_to_reach_p_ge_0p05=m, removal_path=removed)

# C
import pandas as pd  # noqa: E402
hist = pd.read_csv(V / "frozen_inputs/tables/gwtc_events_clean.csv")
man = pd.read_csv(V / "frozen_inputs/tables/gwtc_holdout_manifest.csv")
ho = set(man.loc[man.split == "holdout", "event_name"])
p = hist[hist.is_primary_entry & hist.commonName.isin(ho)]
m5 = pd.to_numeric(p.M_chirp, errors="coerce").to_numpy(float); m5 = m5[np.isfinite(m5) & (m5 > 0)]
pooled = np.concatenate([np.log(m5), ell]); tp = T(pooled)
out["C_pooled_GWTC5holdout_plus_GWTC6_NONPROSPECTIVE"] = dict(n=int(pooled.size), statistic_2loglr=tp,
                                                             p=P(nullN(pooled.size), tp))
# D. Calibrated posterior-aware test. Statistic: S = 2*sum_i (E_post[r(ell)] - log Z)
#    over each event's official PE samples. Null: each event's true ell is drawn from
#    the frozen V3 KDE (H0) or the frozen tilt f1 (power), and is then displaced by an
#    error drawn from that event's own posterior offset distribution. The posterior is
#    assumed to translate with its centre in ell (no population reweighting, no
#    injection-based selection). Exact for r = A cos(k x - phi), using
#    chi_i = mean_s exp(i k d_s), d_s = ell_s - median_i.
pe = np.load(V / "results/gwtc6_pe_chirp_mass_source.npz")
D = {n: np.log(pe[n]) for n in names}
A = float(np.hypot(a, b)); phi = float(np.arctan2(b, a))
chi = np.array([np.mean(np.exp(1j * k * (D[n] - np.median(D[n])))) for n in names])
med = np.array([np.median(D[n]) for n in names])
def S_of_centres(c):
    return float(2 * np.sum(A * np.abs(chi) * np.cos(k * c + np.angle(chi) - phi) - np.log(Z)))
S_obs = float(2 * np.sum([np.mean(A * np.cos(k * D[n] - phi)) - np.log(Z) for n in names]))
assert abs(S_obs - S_of_centres(med)) < 1e-9
offs = [D[n] - np.median(D[n]) for n in names]
def sim(true_sampler, n_rep, seed):
    rng = np.random.default_rng(seed); out = np.empty(n_rep)
    for j in range(n_rep):
        t = true_sampler(rng)
        e = np.array([-o[rng.integers(o.size)] for o in offs])
        out[j] = S_of_centres(t + e)
    return out
from gwtc_unbinned_kde import sample_gaussian_kde as skde  # noqa: E402
nullD = sim(lambda r: skde(r, C, h, N), 10000, 20261014)
def f1_sampler(r):
    o = np.empty(0)
    while o.size < N:
        x = skde(r, C, h, 4 * N); o = np.concatenate([o, x[r.random(x.size) < np.exp(A * np.cos(k * x - phi) - A)]])
    return o[:N]
altD = sim(f1_sampler, 10000, 777)
crit = np.sort(nullD)[::-1][int(np.floor(0.05 * 10001 - 1 - 1e-12))]
out["D_calibrated_posterior_aware"] = dict(
    statistic_posterior_expected=S_obs, null_n=10000, null_mean=float(nullD.mean()), null_sd=float(nullD.std(ddof=1)),
    exceedances=int(np.sum(nullD >= S_obs)), p=P(nullD, S_obs),
    power_under_frozen_alt=float(np.mean((altD > crit) & (altD > 0))), alt_mean=float(altD.mean()),
    mean_abs_chi=float(np.mean(np.abs(chi))), point_estimate_statistic=float(obs),
    model="translation-invariant posterior errors in ln Mchirp; PE-prior weighted; no population/selection reweighting")

(V / "results/postlock_additions.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
