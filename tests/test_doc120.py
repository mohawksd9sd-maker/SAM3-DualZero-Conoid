"""Doc 120 tests: analytic KL-style count for the displaced three-brane lift (count120.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc120")
subprocess.run([sys.executable, os.path.join(D, "count120.py")], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results120.json")))
def test_criteria_preregistered_and_used():
    c = json.load(open(os.path.join(D, "criteria120.json"))); assert R["criteria"] == c and len(c["POSITIVE_requires_all"]) == 2
def test_critical_rates_and_equivariant_dims():
    A = R["A"]; assert A["CP3_good"] and A["kill_CP3"] == {"full": 10, "U1": 4, "SO2U1": 2}
    assert A["C_AC"] == {"U1": 8, "SO2U1": 4, "real": 16, "disp": 6} and A["b2_F3_modes"] == 2
    r7 = A["displacement_sector_rate_minus7"]; assert len(r7) == 1 and r7[0]["real_dim"] == 8 and r7[0]["disp_dim"] == 3 and r7[0]["lam_minus"] == -7.0
    assert any(abs(r["lam_minus"] + 6.772002) < 1e-5 and r["disp_dim"] == 6 for r in A["AC_open_crossings"])
def test_real_structure_three_real_states():
    B = R["B"]; assert B["real_type"] and B["J_preserves_sector"] and B["displacement_complex_dim"] == 3 and B["displacement_real_dim"] == 3
def test_topology_model():
    C = R["C"]; assert C["e_cup_rank"] == 3 and abs(C["det_e_cup"]) == 2 and C["b2_M"] == 2 and C["b3_M"] == 0 and C["T0_upper"] == 2
def test_count_and_verdict():
    D_ = R["D"]; assert D_["best_case_excess_at_minus7"] == {"U1": -9, "SO2U1": -3} and D_["best_case_excess_U1_any_rate"] == -1
    v = R["verdict"]; assert v["P2"] and not v["P1"] and v["within_KL_framework"] == "NEGATIVE" and v["strict_preregistered"] == "INCONCLUSIVE" and not v["significant"]
