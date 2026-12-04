"""Doc 102 tests: the middle point of the Atiyah-Witten sphere (mid102.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc102")
subprocess.run([sys.executable, os.path.join(D, "mid102.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_mid102.json")))
def test_curve_and_breaking():
    o = R["1"]
    assert all(v < 1e-10 for v in o["constraint"].values()) and all(v < 1e-10 for v in o["z2err"].values())
    assert o["sym"] == [6, 2, 2, 2, 2]
    t = o["table3"]
    assert t["2,1"] == ["zero", 3] and t["3,1"] == ["pole", 3] and t["1,1"][0] == "val"
def test_gauge_at_middle_no_chirality():
    assert R["2"]["codim_at_middle"] == 4 and R["2"]["chiral_points"] == 0
def test_sym_vacua():
    for N, v in R["3"].items():
        assert v["witten_index"] == int(N) and abs(v["monodromy_deg"] - 360 / int(N)) < 1e-6
def test_c_periods():
    for N, v in R["4"].items():
        assert v == ([0.5, 1.5] if int(N) % 2 else [0.0, 1.0])
def test_normalisability_and_topology():
    assert R["5"]["3"][-1] > 1000 and R["5"]["4"][-1] < 1.0
    assert R["6"]["betti"] == [1, 0, 0, 2, 0, 0, 1] and R["6"]["doublets"] == 0
