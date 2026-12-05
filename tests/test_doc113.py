"""Doc 113 tests: numerical attempt at a G2 structure with SU(3)/T^2 cones (numeric113.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc113")
subprocess.run([sys.executable, os.path.join(D, "numeric113.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_numeric113.json")))
def test_invariant_forms_from_bracket():
    assert R["0"]["invariant"] and R["0"]["d_ok"] and abs(R["0"]["phipsi"] - 7) < 1e-9
def test_ode_and_closed_form_torsion():
    assert R["1"]["ode_res"] < 1e-7 and R["1"]["dens_err"] < 1e-7
def test_validation_cone_and_bryant_salamon():
    v = R["1"]
    assert v["cone"] < 1e-12 and v["bs"] < 1e-12 and v["ode_vs_exact"] < 1e-6 and 1.7 < v["order"] < 2.2
def test_apex_exponents():
    assert R["2"]["exponents"] == [-4.0, -4.0, -1.0]
def test_suspension_stalls_at_sine_cone():
    f = R["4"]
    assert all(r["rel"] > -1e-9 for r in f["runs"].values())
    assert abs(f["best"] / f["F_sine"] - 1) < 1e-4 and f["F_sine"] > 100
def test_verdict():
    v = R["6"]
    assert not v["three_cone_built"] and not v["near_torsion_free"] and v["k"] is None and not v["significant"]
