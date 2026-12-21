"""Independent regression checks for the isolated historical replay."""
from pathlib import Path
import json
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "research/selection_adjusted_significance/calibrate.cjs"

@pytest.mark.skipif(shutil.which("node") is None, reason="Node.js not installed")
def test_selection_adjusted_frozen_integrity_and_smoke():
    result = json.loads(subprocess.check_output(["node", str(SCRIPT), "--smoke"], cwd=ROOT))
    assert result["check"]["frozen_inputs"] == 21
    assert result["check"]["n"] == 344
    assert result["check"]["T"] == pytest.approx(27.74937425490783, abs=1e-9)
    assert result["check"]["scan"]["best"]["k"] == pytest.approx(9.794117647058824)
    assert result["simulation"]["fitMax"] < 2e-7
    assert result["simulation"]["directMax"] < 1e-12

def test_selection_adjusted_receipts():
    data = json.loads((SCRIPT.parent / "results.json").read_text())
    assert len(data["verified_inputs"]) == 21
    assert all(data["verified_inputs"].values())
    assert data["status"]["C"] == "INCOMPLETE_HISTORICAL_SELECTION_RULE"
    for label in ("fixed", "A", "B"):
        batches = data["receipts"]["weighted"]
        n = sum(b["n"] for b in batches)
        p = sum(b["results"][label][-1]["sum"] for b in batches) / n
        assert data["statistics"]["kde"][label]["p"] == pytest.approx(p)
    assert data["statistics"]["kde"]["A"]["z"] > 5
    assert data["statistics"]["kde"]["B"]["z"] < 5

def test_replay_against_original_scipy_optimizer():
    import sys
    import numpy as np
    sys.path.insert(0, str(ROOT / "scripts"))
    from gwtc_unbinned_kde import fit_mode_at_k
    v3 = json.loads((ROOT / "validation/GWTC6_20261217/frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json").read_text())
    train = np.array(v3["train_ell"])
    h = v3["selected_bandwidth"]
    original = fit_mode_at_k(train, train, h, 9.7)
    data = json.loads((SCRIPT.parent / "results.json").read_text())
    independent = data["observed"]["fit"]
    assert independent["a"] == pytest.approx(original.a, abs=2e-6)
    assert independent["b"] == pytest.approx(original.b, abs=2e-6)
    assert independent["train"] == pytest.approx(original.train_delta_2logl, abs=1e-7)
