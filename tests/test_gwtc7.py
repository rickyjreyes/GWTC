import sys, json
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation/GWTC7"))
import run as g
import calibration as c


def test_history():
    s = g.history()
    assert np.allclose(
        [s[:104].sum(), s[104:].sum(), s.sum()],
        [9.950185579607101, 5.501922928433937, 15.45210850804104],
        rtol=0,
        atol=1e-11,
    )
    assert [c.mc(len(v), v.sum())["count"] for v in (s[:104], s[104:], s)] == [9, 83, 0]
    assert c.calibrate(171, s.sum())["z"] == pytest.approx(3.95497, abs=0.0001)
    assert c.k == 9.7 and c.h == 0.19675997038948742
    assert c.A == pytest.approx(0.38534801946867075, abs=1e-14)
    assert np.arctan2(c.b, c.a) == pytest.approx(1.0982350914698238, abs=1e-14)


def test_release(tmp_path):
    pin = g.digest(g.manifest)
    g.verify(pin)
    with pytest.raises(ValueError):
        g.verify("wrong")
    payload = g.read(g.V / "data/raw/gwosc_allevents_raw.json")
    names = []
    for i, m in enumerate([12.0, 16.0, None]):
        n = "GW991231_23595" + str(i)
        names.append(n)
        payload["events"][n + "-v1"] = {
            "commonName": n,
            "catalog.shortName": "GWTC-7.0",
            "chirp_mass_source": m,
            "p_astro": 0.5,
            "GPS": 1900000000 + 10 * i,
        }
    raw = tmp_path / "raw"
    raw.write_text(json.dumps(payload))
    lock = tmp_path / "receipt"
    lock.write_text(
        json.dumps(
            dict(
                catalog="GWTC-7.0",
                official_names=names,
                manifest=pin,
                raw_sha256=g.digest(raw),
            )
        )
    )
    result, s = g.evaluate(raw, lock, pin)
    assert result["primary"]["N"] == 2 and result["retrospective_pool"]["N"] == 173
    assert result["invalid_mass"] == names[2:]
    assert len(g.robustness(s, names[:2])["influence"]) == 2
    raw.write_text("{}")
    with pytest.raises(ValueError):
        g.evaluate(raw, lock, pin)


def test_alias():
    df = g.pd.read_csv(g.V / "data/gwtc6_cumulative_clean.csv")
    extra = df.iloc[[0]].assign(
        commonName="GW991231_235959", catalog_version="GWTC-7.0"
    )
    with pytest.raises(ValueError, match="alias"):
        g.select(g.pd.concat([df, extra]))


def test_pe(tmp_path):
    path = tmp_path / "pe.npz"
    x = np.log(np.full(100, 14.0))
    w = np.ones_like(x)
    np.savez(
        path, names=["a"], ell_a=x, weight_a=w, inj_ell=x, inj_weight=w, generated=1000
    )
    r = g.physical(path, ["a"])
    assert (
        abs(r["statistic_2loglr"]) < 1e-12
        and abs(r["tilted_vs_four_peak_2logLR"]) < 1e-12
    )
    with pytest.raises(ValueError):
        g.physical(path, ["b"])
