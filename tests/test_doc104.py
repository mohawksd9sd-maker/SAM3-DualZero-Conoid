"""Doc 104 tests: compact G2 status and S3 mass textures (compact104.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc104")
subprocess.run([sys.executable, os.path.join(D, "compact104.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_compact104.json")))
def test_no_isolated_orbifold_points():
    assert R["1"]["minfix"] >= 1
    j = R["1"]["joyce"]
    assert all(j[k]["codim"] == 4 and j[k]["components"] == 16 for k in ("a", "b", "g"))
    assert all(j[k]["components"] == 0 for k in ("ab", "ag", "bg", "abg"))
def test_s3_degenerate_and_tuning():
    ev = R["2"]["ev"]; assert abs(ev[0] - ev[1]) < 1e-12
    assert R["2"]["tune"]["up"]["dV"] < 0.02
def test_democratic_mixing_excluded():
    m = R["3"]["dem_mix"]
    assert abs(m["s12sq"] - 0.5) < 1e-9 and abs(m["s23sq"] - 2 / 3) < 1e-9 and m["s13sq"] < 1e-12
    assert R["3"]["ckm_z2_offdiag"] < 1e-9 and R["3"]["ckm_z2_23"] > 0.01
def test_texture_fits_and_ckm_failure():
    assert all(v["resid"] < 1e-8 for v in R["3"]["fits"].values())
    assert R["3"]["best_chi2"] > 10
def test_koide_not_forced():
    k = R["4"]
    assert k["qmin"] < 0.4 and k["qmax"] > 0.9 and k["frac"] < 0.01
