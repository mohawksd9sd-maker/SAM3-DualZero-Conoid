"""Doc 103: G2 cones over CP^3 and SU(3)/T^2 (cones103.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc103")
subprocess.run([sys.executable, os.path.join(D, "cones103.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_cones103.json")))
def test_topology():
    t = R["1"]
    assert (t["CP3"]["b2Y"], t["CP3"]["b2M"], t["CP3"]["classical_limits"]) == (1, 0, 1)
    assert (t["SU3/T2"]["b2Y"], t["SU3/T2"]["b2M"], t["SU3/T2"]["euler"], t["SU3/T2"]["classical_limits"]) == (2, 1, 6, 3)
def test_three_branches_and_mirrors():
    s = R["2"]
    assert s["sumw"] < 1e-12 and s["tau_ok"] and s["branches"] == 3
    assert "v*Abs(lambda)" in s["masses"]
def test_quiver_anomalies():
    assert R["3"]["cp3"] == [3, -3] and R["3"]["ring3"] == [0.0, 0.0, 0.0]
def test_trinification():
    f = R["4"]
    assert abs(f["trQ"]) < 1e-12 and abs(f["trQ3"]) < 1e-12 and abs(f["s2"] - 0.375) < 1e-12
    assert sorted(d["Y"] for d in f["doublets"]) == [-0.5, -0.5, 0.5]
    b = f["branches"]
    assert b["V = v 1 (full)"] == {"unbroken_dim": 9, "massive_pairs": 9, "massless_pairs": 0}
    assert b["V = diag(0,0,v) (rank 1)"]["unbroken_dim"] == 9 and b["V = diag(0,0,v) (rank 1)"]["massless_pairs"] == 6
def test_counting_and_finiteness():
    assert R["5"]["orbit_sizes"] == [3, 6]
    assert R["5"]["b"]["3"] == 0 and R["5"]["b"]["2"] > 0 and R["5"]["b"]["4"] < 0
def test_running():
    r = R["6"]
    assert 1e16 < r["MU"] < 3e16 and abs(r["as_pred"] - 0.118) < 0.003 and abs(r["s2_pred"] - 0.2312) < 0.001
