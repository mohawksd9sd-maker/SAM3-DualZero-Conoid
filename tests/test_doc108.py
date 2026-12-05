"""Doc 108 tests: does the geometry supply doc 107's assumptions? (struct108.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc108")
subprocess.run([sys.executable, os.path.join(D, "struct108.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_struct108.json")))
def test_s3_representations():
    iso = R["1a"]["iso"]; assert iso["1/z"] and iso["id"] and not iso["1-z"]
    d = R["1a"]["dec"]
    assert d["permutation of the 3 points"] == {"A1": 1.0, "A2": 0.0, "E": 1.0}
    assert abs(d["spin 1 (vector), holomorphic S3 = D3"]["A2"] - 1) < 1e-9 and abs(d["spin 1 (vector), antiholomorphic transpositions = C3v"]["A1"] - 1) < 1e-9
    assert R["1b"]["same"] is True
def test_su3_real_subgroup_spin1():
    assert all(abs(x - 2) < 1e-9 for x in R["1c"]["cas_so3"])
    assert sorted(round(x, 6) for x in R["1c"]["cas_iso"]) == [0.0, 0.75, 0.75]
def test_phase_any_nonzero():
    p = R["2"]["phases"]; assert R["2"]["chk"] < 1e-10
    assert all(p[k]["maxdev"] < 1e-6 for k in ("pi/2", "pi/3", "pi/6", "0.3")) and p["0"]["maxdev"] > 0.1
    assert R["2"]["diag_maxdev"] > 0.1
def test_finite_s3_not_enough_and_delta():
    assert R["3"]["frac"] < 0.05
    f = R["4"]; assert f["chkp"] < 1e-12 and abs(f["kappa"] - 1 / 486) > 10 * f["kappa_s"]
def test_predictions_and_verdict():
    p = R["5"]; assert 0.0588 < p["sum"] < 0.0600 and p["mbb"][1] < 0.005
    assert R["6"]["significant"] is False and R["6"]["spin1_forced"] is False
