"""Doc 107 tests: searching for a rule that forces the Koide half-norm condition (half107.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc107")
subprocess.run([sys.executable, os.path.join(D, "half107.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_half107.json")))
def test_half_norm_and_light_cone():
    assert abs(R["1"]["x"] - 0.5) < 1e-5 and abs(R["1"]["null"]) < 1e-5
def test_entropy_and_koide_potential():
    e = R["2"]["entropy"]
    assert e["max entropy over (singlet, doublet)"] == 0.5 and abs(e["max entropy over 3 Z3 characters (1/3 each)"] - 1 / 3) < 1e-12
    assert abs(R["2"]["koide_potential_Q"] - 2 / 3) < 1e-6 and R["2"]["koide_potential_x_pos"] < 1e-3
def test_spin1_mechanism():
    p = R["2"]["pots"]
    assert p["n_koide"] > 100 and p["maxdev"] < 1e-6
    assert p["kappa_med"] > 1e-2
    assert p["inphase_spread"][1] - p["inphase_spread"][0] > 0.5
    ex = R["2"]["extrema"]
    assert abs(ex["max polarisation |<S>| (coherent)"] - 0.5) < 1e-5 and abs(ex["min concurrence (separable / unentangled)"] - 0.5) < 1e-5
def test_qed_and_tau():
    assert R["2h"]["dK"] > 5e-4
    t = R["3"]
    assert abs(t["mt_pole"] - 1776.93) < 0.09 and abs(t["mt_run"] - 1776.93) > 5
def test_neutrinos_and_verdict():
    n = R["3"]["nus"]
    assert len(n["NO (-1, 1, 1)"]) == 1 and 0.0588 < n["NO (-1, 1, 1)"][0]["sum"] < 0.0642
    assert n["NO (1, 1, 1)"] == [] and all(s["sum"] > 0.0642 for k, v in n.items() if k.startswith("IO") for s in v)
    assert R["4"]["significant"] is False
