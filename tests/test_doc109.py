"""Doc 109 tests: searching for a continuous family symmetry on the three conical points (family109.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc109")
subprocess.run([sys.executable, os.path.join(D, "family109.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_family109.json")))
def test_isometry_nogo():
    o = R["1"]
    assert o["stab"] == 6 and o["g2"] == 14 and o["ker"] == 0 and o["stab_v"] == 8
def test_anomalies_and_conjugation():
    t = R["2"]
    assert 0 not in t["anom"] and t["ev_def"] < 1e-12
def test_needed_group():
    t = R["2"]
    assert t["dimG"] == 4 and t["perm_ok"] is True and t["s3_quartics"] - 2 >= 4
def test_interpoint_ratio():
    sep = R["2"]["sep"]
    assert abs(sep["-0.6667"]["x"] - 0.5) < 1e-5 and abs(sep["-0.6667"]["Q"] - 2 / 3) < 1e-4
    assert all(abs(v["x"] - v["pred"]) < 1e-5 for v in sep.values())
    assert abs(sep["-1.0000"]["Q"] - 1.0) < 1e-4
def test_predictions_and_verdict():
    assert 50 < R["3"]["MoverG_TeV"] < 1000
    assert R["4"]["significant"] is False and R["4"]["forced"] is False
