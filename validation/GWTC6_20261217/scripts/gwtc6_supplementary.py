#!/usr/bin/env python3
"""GWTC-6.0 independent validation: supplementary analyses around the frozen
primary test of protocols/future_gwtc_v1.json.

Written and committed BEFORE the GWTC-6.0 residual statistic was evaluated.
It never changes k, amplitude, phase, normalizer, KDE centers/bandwidth,
selection rules, null models or thresholds. Every quantity here is either
(a) an original repository test re-applied unchanged to the locked event set,
or (b) a declared supplementary/descriptive diagnostic. None of (b) can
override the primary verdict.

Usage (run from a directory whose tables/ hold the byte-exact frozen inputs):

  python gwtc6_supplementary.py --events-json events.json --label GWTC-6.0 \
      --out results/supplementary.json [--posterior-npz pe.npz] [--interval-csv x.csv]

events.json: {"names": [...], "M_chirp": [...], "M_chirp_lower": [...],
              "M_chirp_upper": [...], "source_class": [...]}
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "scripts"))
from gwtc_unbinned_kde import (  # noqa: E402
    fixed_log_likelihood_ratio, fixed_model_null, fit_mode_at_k, sample_gaussian_kde)
from gwtc_structured_null import StructuredNullParams, structured_fixed_statistic_null  # noqa: E402
import evaluate_frozen_gwtc_holdout as V1  # noqa: E402

THRESH = 0.05
PRIMARY_N, PRIMARY_SEED = 10000, 20261014   # protocols/future_gwtc_v1.json
V3_SEED, V4_SEED, V1_SEED = 314159, 2718281, 271828  # original evaluator defaults


def pval(null, obs):
    n = len(null); ge = int(np.sum(null >= obs))
    p = (1 + ge) / (1 + n)
    # binomial MC standard error of the exceedance probability + Clopper-Pearson 95%
    from scipy.stats import beta
    lo = 0.0 if ge == 0 else float(beta.ppf(0.025, ge, n - ge + 1))
    hi = float(beta.ppf(0.975, ge + 1, n - ge))
    return dict(exceedances=ge, null_n=n, p=float(p),
                mc_se=float(math.sqrt(p * (1 - p) / n)), exceed_rate_cp95=[lo, hi])


def critical_value(null, alpha=THRESH):
    """Smallest observed t for which (1+#null>=t)/(1+N) < alpha."""
    s = np.sort(null)[::-1]
    n = len(s); m = int(math.floor(alpha * (1 + n) - 1 - 1e-12))  # allowed exceedances
    m = max(m, 0)
    return float(s[m]) if m < n else float(s[-1])  # t must exceed s[m] (strict >)


def residual(ell, k, a, b):
    return a * np.cos(k * ell) + b * np.sin(k * ell)


def sample_tilted(rng, centers, h, n, k, a, b, scale=1.0):
    """Exact rejection sampler from f1 = f0*exp(scale*r)/Z (V3 KDE f0)."""
    amp = scale * math.hypot(a, b)
    out = np.empty(0)
    while out.size < n:
        x = sample_gaussian_kde(rng, centers, h, 4 * n)
        acc = rng.random(x.size) < np.exp(scale * residual(x, k, a, b) - amp)
        out = np.concatenate([out, x[acc]])
    return out[:n]


def power(centers, h, n, k, a, b, Z, null, scale, sims, seed):
    from gwtc_unbinned_kde import mode_normalizer
    rng = np.random.default_rng(seed)
    crit = critical_value(null)
    stats = np.empty(sims)
    for i in range(sims):
        x = sample_tilted(rng, centers, h, n, k, a, b, scale)
        stats[i] = fixed_log_likelihood_ratio(x, k, a, b, Z)
    return dict(alt_amplitude_scale=scale, sims=sims, seed=seed, critical_stat=crit,
                power=float(np.mean((stats > crit) & (stats > 0))),
                alt_mean_stat=float(stats.mean()), alt_sd_stat=float(stats.std(ddof=1)))


def split_normal_draws(rng, m, lo, hi, draws):
    """Catalog 90% interval -> split normal (sigma = half-width/1.645), truncated > 0."""
    m = np.asarray(m, float); slo = np.abs(np.asarray(lo, float)) / 1.6448536; shi = np.asarray(hi, float) / 1.6448536
    out = np.empty((draws, m.size))
    for j in range(m.size):
        pl = slo[j] / (slo[j] + shi[j]) if (slo[j] + shi[j]) > 0 else 0.5
        got = np.empty(0)
        while got.size < draws:
            u = rng.random(2 * draws); z = np.abs(rng.standard_normal(2 * draws))
            x = np.where(u < pl, m[j] - z * slo[j], m[j] + z * shi[j])
            got = np.concatenate([got, x[x > 0]])
        out[:, j] = got[:draws]
    return out


def realization_summary(stats, null):
    ps = np.array([(1 + np.sum(null >= s)) / (1 + len(null)) for s in stats])
    return dict(realizations=int(len(stats)), stat_median=float(np.median(stats)),
                stat_p16_p84=[float(np.percentile(stats, 16)), float(np.percentile(stats, 84))],
                p_median=float(np.median(ps)), frac_p_lt_0p05_and_positive=float(np.mean((ps < THRESH) & (stats > 0))),
                frac_stat_positive=float(np.mean(stats > 0)))


def phase_fit(ell, centers, h, k, frozen_phase, boot, seed):
    """DESCRIPTIVE ONLY: refit (a,b) at fixed k on the new events; never used for a verdict."""
    f = fit_mode_at_k(ell, centers, h, k)
    rng = np.random.default_rng(seed)
    ph, am = [], []
    for _ in range(boot):
        g = fit_mode_at_k(rng.choice(ell, ell.size, replace=True), centers, h, k)
        ph.append(g.phase_atan2_b_a); am.append(g.amplitude)
    ph = np.array(ph); d = np.angle(np.exp(1j * (ph - frozen_phase)))
    dpt = float(np.angle(np.exp(1j * (f.phase_atan2_b_a - frozen_phase))))
    return dict(k_fixed=k, a=f.a, b=f.b, amplitude=f.amplitude, phase=f.phase_atan2_b_a,
                in_sample_delta_2logl_refit=f.train_delta_2logl,
                phase_minus_frozen_rad=dpt, bootstrap_n=boot, bootstrap_seed=seed,
                phase_diff_boot_p16_p84=[float(np.percentile(d, 16)), float(np.percentile(d, 84))],
                phase_diff_boot_p2p5_p97p5=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))],
                amplitude_boot_p16_p84=[float(np.percentile(am, 16)), float(np.percentile(am, 84))],
                frac_boot_within_pi_over_2_of_frozen=float(np.mean(np.abs(d) < math.pi / 2)),
                projected_amplitude_on_frozen_phase=float(f.amplitude * math.cos(dpt)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--events-json", required=True, type=Path)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--posterior-npz", type=Path, help="per-event chirp_mass_source samples")
    ap.add_argument("--power-sims", type=int, default=10000)
    ap.add_argument("--unc-draws", type=int, default=2000)
    ap.add_argument("--boot", type=int, default=500)
    args = ap.parse_args()
    ev = json.loads(args.events_json.read_text())
    names = list(ev["names"]); m = np.asarray(ev["M_chirp"], float)
    ok = np.isfinite(m) & (m > 0)
    names = [n for n, o in zip(names, ok) if o]; m = m[ok]
    ell = np.log(m); N = int(ell.size)
    v3 = json.loads(Path("tables/gwtc_v3_frozen_unbinned_kde_mode.json").read_text())
    v4 = json.loads(Path("tables/gwtc_v4_frozen_structured_null.json").read_text())
    v1 = json.loads(Path("tables/gwtc_frozen_mode.json").read_text())
    C = np.asarray(v3["train_ell"], float); h = float(v3["selected_bandwidth"])
    f = v4["fixed_mode"]; k, a, b, Z = f["k"], f["a_cos"], f["b_sin"], f["normalizer_Z"]
    R = dict(label=args.label, n_events=N, events=names,
             n_inside_v3_training_span=int(np.sum((ell >= v3["train_ell_min"]) & (ell <= v3["train_ell_max"]))))

    # --- Primary statistic reproduced (identical arithmetic to evaluate_future_gwtc.py) ---
    obs = fixed_log_likelihood_ratio(ell, k, a, b, Z)
    null = fixed_model_null(kde_centers=C, bandwidth=h, n_events=N, k=k, a=a, b=b,
                            normalizer=Z, null_n=PRIMARY_N, seed=PRIMARY_SEED)
    pr = pval(null, obs)
    pr.update(statistic_2loglr=obs, null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)),
              z_vs_null=float((obs - null.mean()) / null.std(ddof=1)), critical_stat_alpha_0p05=critical_value(null),
              verdict="PASS" if (obs > 0 and pr["p"] < THRESH) else "FAIL")
    R["primary_recomputed"] = pr
    np.save(args.out.with_suffix(".primary_null.npy"), null)

    # --- Original V3 frozen KDE mode (k=9.794) re-applied, original seed ---
    o3 = fixed_log_likelihood_ratio(ell, v3["k_star"], v3["a_cos"], v3["b_sin"], v3["normalizer_Z"])
    n3 = fixed_model_null(kde_centers=C, bandwidth=h, n_events=N, k=v3["k_star"], a=v3["a_cos"],
                          b=v3["b_sin"], normalizer=v3["normalizer_Z"], null_n=10000, seed=V3_SEED)
    r3 = pval(n3, o3); r3.update(statistic_2loglr=o3, k=v3["k_star"],
                                 verdict="PASS" if (o3 > 0 and r3["p"] < THRESH) else "FAIL")
    R["v3_unbinned_kde_frozen_mode"] = r3

    # --- Original V1 binned polynomial frozen mode (k=9.602) re-applied, original seed ---
    r1 = V1.evaluate(m, v1, null_n=10000, seed=V1_SEED)
    R["v1_binned_polynomial_frozen_mode"] = {kk: r1[kk] for kk in (
        "holdout_positive_n", "holdout_in_support_n", "holdout_outside_support_n", "k_frozen",
        "holdout_delta_deviance", "holdout_p", "null_mean_delta", "null_sd_delta", "verdict")}

    # --- Original V4 structured non-periodic population nulls, original seeds/grid ---
    v4rows = []
    for i, sc in enumerate(v4["structured_null_scenarios"]):
        nn = structured_fixed_statistic_null(params=StructuredNullParams.from_dict(sc["params"]), n_events=N,
                                             k=k, a=a, b=b, normalizer=Z, null_n=10000,
                                             seed=V4_SEED + i * 1000003, grid_n=4096)
        rr = pval(nn, obs); rr.update(scenario=sc["name"], gamma=sc["selection_gamma"],
                                      null_mean=float(nn.mean()), null_sd=float(nn.std(ddof=1)),
                                      verdict="PASS" if (obs > 0 and rr["p"] < THRESH) else "FAIL")
        v4rows.append(rr)
    R["v4_structured_nulls"] = dict(scenarios=v4rows, worst_p=max(r["p"] for r in v4rows),
                                    overall="PASS_ALL_STRUCTURED_NULLS" if obs > 0 and max(r["p"] for r in v4rows) < THRESH
                                    else "FAIL_AT_LEAST_ONE_STRUCTURED_NULL")

    # --- Power of the primary test at this N (alternative = the frozen model itself) ---
    R["power"] = [power(C, h, N, k, a, b, Z, null, s, args.power_sims, 777 + j)
                  for j, s in enumerate((1.0, 0.5))]
    R["power"][0]["note"] = "alt = exact frozen V4 tilt of the V3 KDE (amplitude 0.3853, phase 1.0982)"
    R["power"][1]["note"] = "alt = same phase, half amplitude (sensitivity)"

    # --- Effect size ---
    R["effect_size"] = dict(stat_per_event=obs / N,
                            expected_stat_per_event_under_frozen_alt=R["power"][0]["alt_mean_stat"] / N,
                            expected_stat_per_event_under_null=float(null.mean()) / N,
                            mean_residual_r=float(np.mean(residual(ell, k, a, b))), log_Z=math.log(Z),
                            fraction_of_frozen_alt_effect=float((obs - null.mean()) / (R["power"][0]["alt_mean_stat"] - null.mean())))

    # --- Phase agreement (descriptive) ---
    R["phase_agreement_descriptive"] = phase_fit(ell, C, h, k, f["phase_atan2_b_a"], args.boot, 99)

    # --- Measurement-uncertainty sensitivity (catalog 90% intervals) ---
    if "M_chirp_lower" in ev:
        lo = np.asarray(ev["M_chirp_lower"], float)[ok]; hi = np.asarray(ev["M_chirp_upper"], float)[ok]
        dr = split_normal_draws(np.random.default_rng(4242), m, lo, hi, args.unc_draws)
        st = np.array([fixed_log_likelihood_ratio(np.log(d), k, a, b, Z) for d in dr])
        R["measurement_uncertainty_catalog_intervals"] = realization_summary(st, null)

    # --- Posterior-aware sensitivity (official PE samples; PE-prior weighted) ---
    if args.posterior_npz and args.posterior_npz.exists():
        pe = np.load(args.posterior_npz, allow_pickle=False)
        have = [n for n in names if n in pe.files]
        rng = np.random.default_rng(5151)
        st = []
        for _ in range(args.unc_draws):
            x = np.array([pe[n][rng.integers(pe[n].size)] for n in have])
            st.append(fixed_log_likelihood_ratio(np.log(x), k, a, b, Z))
        st = np.array(st)
        nul_pe = null if len(have) == N else fixed_model_null(kde_centers=C, bandwidth=h, n_events=len(have), k=k,
                                                             a=a, b=b, normalizer=Z, null_n=PRIMARY_N, seed=PRIMARY_SEED)
        exp_r = np.array([np.mean(residual(np.log(pe[n]), k, a, b)) for n in have])
        R["posterior_aware"] = dict(n_events_with_samples=len(have), missing=sorted(set(names) - set(have)),
                                    **realization_summary(st, nul_pe),
                                    posterior_expected_statistic=float(2 * np.sum(exp_r - math.log(Z))),
                                    limitation="PE-prior-weighted samples; no population reweighting or injection-based selection")

    # --- Subsets (selection sensitivity; reported, never substituted) ---
    sub = {}
    cls = np.asarray(ev.get("source_class", ["?"] * len(ok)))[ok]
    for name, mask in (("inside_v3_training_span", (ell >= v3["train_ell_min"]) & (ell <= v3["train_ell_max"])),
                       ("BBH_only_mass_heuristic", cls == "BBH")):
        if mask.sum() >= 5 and mask.sum() < N:
            o = fixed_log_likelihood_ratio(ell[mask], k, a, b, Z)
            nn = fixed_model_null(kde_centers=C, bandwidth=h, n_events=int(mask.sum()), k=k, a=a, b=b,
                                  normalizer=Z, null_n=PRIMARY_N, seed=PRIMARY_SEED)
            sub[name] = dict(n=int(mask.sum()), statistic_2loglr=o, **pval(nn, o))
        else:
            sub[name] = dict(n=int(mask.sum()), note="identical to full set or too small")
    R["selection_subsets"] = sub
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(R, indent=2) + "\n")
    print(json.dumps({kk: R[kk] for kk in ("label", "n_events", "primary_recomputed")}, indent=2))


if __name__ == "__main__":
    main()
