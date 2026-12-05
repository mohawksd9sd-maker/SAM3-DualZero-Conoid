"""Doc 111 tests: compact G2 with three SU(3)/T^2 cones - construction attempt and obstructions (compact111.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc111")
subprocess.run([sys.executable, os.path.join(D, "compact111.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_compact111.json")))
def test_link_topology():
    assert R["0"]["betti"] == [1, 0, 2, 0, 2, 0, 1] and R["0"]["chi"] == 6
def test_orbifold_nogo():
    assert R["1"]["lef"] == {"1": 2, "-1": 0}
def test_nk_normalisation_and_spectrum():
    t = R["3"]
    assert abs(t["a2"] - 1 / 3) < 1e-12 and abs(t["ric"] - 5) < 1e-12
    sp = t["spec"]
    assert sp[1][0] == 12.0 and sp[1][1] == 16 and sp[2][0] == 24.0
    assert abs(t["first_root"] - (-5 + 73 ** 0.5) / 2) < 1e-12
def test_associative_cones_and_ratio():
    assert all(abs(v - 1) < 1e-12 for v in R["5"]["calib"])
    assert R["5"]["pair_over_self"] == -4.0
def test_verdict():
    assert R["4"]["conditions_with_S3"] == 1 and R["6"]["built"] is False and R["6"]["significant"] is False
