"""Doc 112 tests: pair vs self associative counts for three SU(3)/T^2 cone points (count112.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc112")
subprocess.run([sys.executable, os.path.join(D, "count112.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_count112.json")))
def test_ratio_to_Q_dictionary():
    assert abs(R["0"]["Q_k4"] - 2 / 3) < 1e-12 and abs(R["0"]["Q_k1"] - 1 / 3) < 1e-12 and R["0"]["b_over_a_k4"] == -6
def test_local_bryant_salamon():
    assert R["1"]["rate"] == -4 and R["1"]["b3"] == 0 and R["1"]["compact_assoc"] == 0
def test_aw_arcs_ratio_one():
    assert R["2"]["n_pair"] == 1 and R["2"]["n_self"] == 1 and abs(R["2"]["Q"] - 1 / 3) < 1e-12
def test_ends_model_counts():
    s = R["3"]["schemes"]
    assert [v["n_rules"] for v in s.values()] == [3, 9, 81]
    assert [v["max_ratio"] for v in s.values()] == [1.0, 1.0, 4.0]
    assert R["3"]["hits"] == 16 and R["3"]["total"] == 93
def test_toy_mtau_and_neutrinos():
    t = R["5"]["ends k=9 max (toy)"]
    assert t["b_over_a"] == -6 and abs(t["mtau"] - 1776.969) < 0.01 and abs(t["sigma"]) < 1
    n = R["6"]
    assert 0.3e-3 < n["m1"] < 0.4e-3 and abs(n["sum"] - 0.059) < 0.001 and 1.2e-3 < n["mbb"][0] < n["mbb"][1] < 4.0e-3
def test_verdict():
    v = R["7"]
    assert not v["count_forced"] and not v["volumes_forced"] and not v["phase_forced"] and not v["significant"] and v["parked"]
