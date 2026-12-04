"""Doc 98 tests: three-generation survey (gen98.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc98")
def _run():
    subprocess.run([sys.executable, os.path.join(D, "gen98.py")], check=True, stdout=subprocess.DEVNULL)
    return json.load(open(os.path.join(D, "results_gen98.json")))
R = _run()
def test_sm_allows_any_N():
    assert all(v == 0 for k, v in R["A"]["anom"].items() if k != "Witten SU2 doublets")
    assert R["A"]["anom"]["Witten SU2 doublets"] % 2 == 0
    assert R["A"]["Nmax_QCD_AF"] == 8 and R["A"]["Nmax_SU2_AF"] == 5
def test_charge_quantisation_any_odd_Nc():
    for r in R["B"].values():
        assert abs(r["Qp"] - 1) < 1e-12 and abs(r["Qn"]) < 1e-12 and abs(r["Qe"] + 1) < 1e-12
def test_331_forces_three():
    assert R["C"]["allowed"] == [3]
    assert sorted(int(k) for k in R["C"]["anomaly_free"]) == [3, 6, 9]
    assert sorted(round(x) for x in R["C"]["lepton_charges"]) == [-1, 0, 1]
    assert 3.4 < R["C"]["landau_TeV"] < 4.0
def test_index_no_three_on_CP3():
    assert R["D"]["check"] and R["D"]["hits"]["3"] == [] and R["D"]["hits"]["2"] == [-4, 1] and R["D"]["hits"]["1"] == [2]
    assert 3 not in R["D"]["dirac_CP3"].values()
def test_jordan_only_up_to_3():
    j = R["E"]["jordan"]
    assert j["2"] < 1e-10 and j["3"] < 1e-10 and j["4"] > 1
    assert R["E"]["dynkin_auts"]["D4"] == 6 and R["E"]["dynkin_auts"]["D5"] == 2
def test_koide():
    F = R["F"]
    assert abs(F["pull"]) < 1 and abs(F["mtau_pred"] - 1776.97) < 0.01
    assert abs(F["delta"] - 2 / 9) < 1e-4
    assert all(abs(v - 2 / 3) > 0.05 for v in F["quarks"].values())
