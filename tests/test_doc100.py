"""Doc 100 tests: bottom-up geometry (geo100.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc100")
subprocess.run([sys.executable, os.path.join(D, "geo100.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_geo100.json")))
def test_ncg_selection():
    assert R["1"]["a"] == [2] and R["1"]["KO"] == [6]
def test_hypercharges_derived():
    assert R["2"]["Y"] == {"Q_L": "1/6", "u_R": "2/3", "d_R": "-1/3", "L_L": "-1/2", "nu_R": "0", "e_R": "-1"}
    assert all(v == "0" for v in R["2"]["anomalies"].values()) and R["2"]["Qvev"] == "0"
def test_z6():
    assert R["3"]["works"]["1"] is True
def test_distances():
    assert abs(R["4"]["d_gen3"] / R["4"]["inv_mt"] - 1) < 1e-3
    assert R["4"]["comm_colour"] < 1e-12
def test_kk():
    assert R["5"]["D"] == 11 and R["5"]["zero_modes"]["(1, 1)"] == 3
