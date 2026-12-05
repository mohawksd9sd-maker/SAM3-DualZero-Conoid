"""Doc 105 tests: 'light is time' (time105.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc105")
subprocess.run([sys.executable, os.path.join(D, "time105.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_time105.json")))
def test_zigzag_and_checkerboard():
    o = R["1"]
    assert o["flip_err"] < 1e-12 and o["mov_err"] < 1e-12 and o["tw_err"] < 1e-12
    assert o["chk"]["0.001"] < 1e-6 and o["chk"]["0.1"] > o["chk"]["0.01"] > o["chk"]["0.001"]
def test_no_harmonic_ratios():
    assert R["2a"]["q1"] > 100
def test_brannen():
    f = R["2b"]["fits"]
    assert abs(f["leptons (pole)"]["r"] - 1) < 1e-4 and abs(f["leptons (pole)"]["delta"] - 2 / 9) < 3 * R["2b"]["ddelta"]
    assert f["up (M_Z)"]["r"] > 1.2 and R["2b"]["pi_hits"] == []
def test_planck_and_lambda():
    assert R["2c"]["e"] > 1e22
    k = R["2d"]; assert abs(k["e"] - k["tau"]) > 0.02
def test_neutrino_koide():
    n = R["3"]
    assert n["plus"] == [] and len(n["minus"]) == 1
    assert 0.0588 < n["minus"][0]["sum"] < 0.0600 and n["minus"][0]["sum"] < 0.0642
