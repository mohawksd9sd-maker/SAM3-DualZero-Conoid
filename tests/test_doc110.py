"""Doc 110 tests: does the junction fix beta/alpha? (junction110.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc110")
subprocess.run([sys.executable, os.path.join(D, "junction110.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_junction110.json")))
def test_junction_superpotential():
    assert abs(R["1"]["Q_branch"] - 1) < 1e-12
def test_general_superpotentials_leave_Q_free():
    s3, z3 = R["1"]["s3"], R["1"]["z3"]
    assert s3["distinct"] == 0 and s3["n"] > 100 and s3["near"] < 0.01
    assert z3["distinct"] > 100 and z3["max"] - z3["min"] > 0.3 and z3["near"] < 0.01
    assert R["1c"]["b_over_a"] == [-6.0]
def test_dterms():
    d = R["2"]
    assert d["wsum"] < 1e-12 and d["fi_min"] < 0.34 and d["fi_max"] > 0.7
    assert max(d["qth"]) - min(d["qth"]) > 1e-3
def test_one_loop_kahler():
    r = R["3"]["ratios"]
    assert all(abs(v) < 0.01 for v in r.values()) and abs(r["10.0"] - r["1000000.0"]) > 1e-5
def test_verdict():
    assert R["5"]["sign_free"] is True and R["6"]["significant"] is False and R["6"]["forced"] is False
