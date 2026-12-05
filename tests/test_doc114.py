"""Doc 114 tests: reverse gluing of Bryant-Salamon into the SU(3)/T^2 cone (glue114.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc114")
subprocess.run([sys.executable, os.path.join(D, "glue114.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_glue114.json")))
def test_validation_exact_cases():
    v = R["0"]
    assert v["bs"] < 1e-12 and v["bracket"] < 1e-12 and v["cone"] < 1e-12 and v["flux_spread"] < 1e-9 and v["scale"] < 1e-6
def test_rate_minus_four_scaling():
    v = R["1"]
    assert abs(v["slopeC"] - 2) < 0.01 and abs(v["slopeR"] + 3) < 0.01 and abs(v["slopeS"] - 1) < 0.01 and v["annulus"] > 0.999
def test_local_correction_cannot_remove_flux():
    for c in R["2"]["cok"].values():
        assert c["after"] < c["before"] and c["psi_after"] >= c["bound"]
def test_resolution_fluxes_and_y_junction():
    assert max(abs(x) for x in R["3"]["Wsum"]) < 1e-9
    assert sorted(R["3"]["positive"]) == ["012", "021", "102", "120", "201", "210"]
    assert R["3"]["assignments"]["012"]["ratios"] == [1.0, 1.0, 1.0]
def test_verdict():
    v = R["4"]
    assert v["rate_tail_confirmed"] and v["local_cokernel_dim"] == 1 and v["k"] is None and not v["significant"]
