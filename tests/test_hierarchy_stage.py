from pathlib import Path
import sys, json, hashlib
import numpy as np

H = Path("research/hierarchy")
sys.path.insert(0, str(H.resolve()))
import model as h


def test_original_lock():
    d = json.loads(Path("validation/GWTC7/FROZEN_MANIFEST.json").read_bytes())
    for name, sha in d["sha256"].items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == sha
    assert h.F["k"] == 9.7 and h.F["amplitude"] == 0.38534801946867075
    assert h.F["phase_atan2_b_a"] == 1.0982350914698238


def test_shape():
    x = np.linspace(1, 120, 2000)
    assert (h.modulation(x) > 0).all()
    for family in h.families:
        mass = x[:, None]
        q = np.linspace(0.001, 1, 500)
        p = h.mass_law(mass, q, family, 2, 2, 0.1, False)
        assert abs(np.trapezoid(np.trapezoid(p, q, axis=1), x) - 1) < 0.003
        assert not p[mass * q <= 3].any()


def test_historical_support():
    pe = np.load(h.V / "results/gwtc6_pe_chirp_mass_source.npz")
    assert max(pe["GW250206_212530"]) * 2**0.2 < 2.27
    d = json.loads((h.V / "results/gwtc6_included_events.json").read_bytes())
    t = 2 * np.log(h.modulation(d["M_chirp"])[1] / h.F["normalizer_Z"])
    assert len(t) == 67 and abs(t.sum() - 5.5019229284) < 1e-8


def test_likelihood_identity():
    # Pure algebra fixture, not observational data
    x = np.arange(24.0).reshape(3, 2, 4) / 20
    w = h.freeze(x)
    assert np.allclose(np.exp(w).sum(axis=1), 1)
    t, loo = h.predictive(x, w)
    assert np.allclose(t, [0, 3.2, 6.4])
    assert np.allclose(loo, t[:, None] * 0.75)


def test_historical_outputs():
    import pandas as pd

    lock = json.loads((H / "training.json").read_bytes())
    for path, sha in lock["config"].items():
        assert hashlib.sha256((H / path).read_bytes()).hexdigest() == sha
    ledger = pd.read_csv(H / "contributions.csv")
    assert ledger.name.nunique() == len(ledger) == 67
    assert not set(lock["names"]).intersection(ledger.name)
    assert len(set(lock["names"])) == 104
    results = pd.read_csv(H / "diagnostics.csv")
    assert len(results) == 6
    for row in results.itertuples():
        key = row.family + "_" + row.link
        assert np.isclose(ledger[key].sum(), row.T)
        assert np.isclose(ledger[key + "_loo"].min(), row.min_loo)
        assert np.isclose(ledger[key + "_loo"].max(), row.max_loo)
        assert row.status == "INCOMPLETE"
