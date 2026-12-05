"""Doc 106 tests: attempts to derive Koide r = sqrt2 and Brannen delta = 2/9 (koide106.py)."""
import json, math, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc106")
subprocess.run([sys.executable, os.path.join(D, "koide106.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_koide106.json")))
def test_measured_r_delta():
    o = R["0"]
    assert abs(o["r"] - math.sqrt(2)) < 2 * o["sr"] and abs(o["delta"] - 2 / 9) < 2 * o["sdelta"]
def test_r_only_accommodated():
    o = R["1"]
    assert abs(o["ns"] - o["nd"]) / o["ns"] < 1e-4 and abs(o["angle"] - 45) < 1e-3
    assert sum(abs(q - 2 / 3) < 1e-12 for q in o["qs"].values()) == 1
    assert abs(o["q_two_flips"] - 2 / 3) < 1e-12 and o["r_zero"] > 1.45
    assert o["Qmin"] < 0.4 and o["frac"] < 1e-3
def test_delta_geometric_phases_fail():
    c = R["2"]["cands"]
    geo = [k for k in c if not k.startswith("numerology")]
    assert all(abs(c[k]["pull"]) > 1000 for k in geo)
    assert R["2"]["best_q"][1] > 100
    assert len(R["2"]["hits3"]) == 1 and abs(R["2"]["hits3"][0] - 2 / 9) < 1e-9
    assert 0.0005 < R["2"]["p_any"] < 0.02
def test_consequences():
    t = R["3"]
    assert abs(t["mt_koide"] - 1776.93) < 0.09 and abs(t["mtau_pred"] - 1776.93) < 0.09
    assert abs(t["dK"] - 2 / 9) > 100 * t["dKs"]          # r = sqrt2 and delta = 2/9 not both exact
    assert t["qu"]["r"] > 1.6 and t["qd"]["r"] > 1.5
    assert abs(t["ratio_pred"] - t["ratio_meas"]) > 10 * t["ratio_s"]
    assert 0.0588 < t["sum"] < 0.0600
def test_verdict():
    assert R["4"]["forced_r"] is False and R["4"]["forced_d"] is False
