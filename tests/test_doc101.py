"""Doc 101 tests: 'the eighth is of the seven' (seven101.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc101")
subprocess.run([sys.executable, os.path.join(D, "seven101.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_seven101.json")))
def test_eighth_generated_by_seven():
    a = R["A"]
    assert a["lines"] == 7 and a["pair_cover"] and a["sqok"]
    assert a["same"] < 1e-12 and a["comp"] < 1e-12 and a["id2"] < 1e-12
def test_g2_spin7():
    b = R["B"]
    assert b["dimG2"] == 14 and b["fixed7"] == 0 and b["psi_inv"] < 1e-10
    assert b["dimSpin7"] == 21 and b["fixed8"] == 0 and b["g2_in_spin7"] < 1e-10 and b["spinor"]
def test_clifford_and_furey():
    c = R["C"]
    assert c["cliff"] < 1e-12 and c["volres"] < 1e-12 and c["car"] < 1e-12
    assert c["mult"] == {"0": 1, "1": 3, "2": 3, "3": 1} and c["dimu3"] == 9
def test_su3_and_no_generation_symmetry():
    d = R["D"]
    assert d["dimSU3"] == 8 and d["dec7"] == {"singlets": 1, "triplet_real_dims": 6}
    assert d["u4"] == 16 and d["g2J"] == 8 and d["inter2"] == 3 and d["centraliser"] == 0
def test_fano_group():
    e = R["E"]
    assert e["order"] == 168 and e["signed"] == 1344 and e["classes"] == 6 and e["sols"] == [[3, 3, 8]]
def test_atiyah_witten():
    f = R["F"]
    assert f["prod_err"] < 1e-12 and f["at_own"] < 1e-12 and f["flip"] < 1e-10
    assert f["loc"] == {"1": "0", "2": "1.000", "3": "inf"} and f["fixed"] == [2]
def test_counts_and_weinberg():
    assert R["G"]["counts"]["3"] > 0 and len(R["G"]["counts"]) > 5
    assert abs(R["H"]["s2_su3"] - 0.25) < 1e-12 and 3.4 < R["H"]["mu_TeV"] < 4.0
