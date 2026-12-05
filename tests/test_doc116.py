"""Doc 116 tests: Foscolo's second-order obstruction on SU(3)/T^2 and its restriction to the doc 115 survivors (quad116.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc116")
subprocess.run([sys.executable, os.path.join(D, "quad116.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_quad116.json")))
def test_nk_structure_and_ms_deformation():
    v = R["nk_structure"]; m = R["ms_validation"]
    assert v["d_om0_minus_3ReOm"] < 1e-12 and v["d_ImOm_plus_2om2"] < 1e-12
    assert m["T_equivariance"] < 1e-12 and m["coclosed"] < 1e-12 and m["primitive"] < 1e-12 and m["type11_resid"] < 1e-12
    assert abs(m["rayleigh_mu"] - 12) < 1e-9 and m["laplace_resid"] < 1e-9
def test_hitchin_duals():
    d = R["duals"]
    assert d["dual_ReOm_err"] < 1e-12 and d["dual_phase_err"] < 1e-12 and d["rhat_plus_star_rho"] < 1e-7
def test_pointwise_polynomial():
    p = R["pointwise_fit"]
    assert abs(p["coef_v1v2v3"] + 72) < 1e-8 and abs(p["coef_Rez"] + 256) < 1e-7 and abs(p["dv_ratio"] - 4) < 1e-9
def test_average_reproduces_foscolo():
    a = R["average"]
    assert a["n_invariants"] == 2 and abs(a["kappa"] - 19.2) < 1e-6 and abs(a["f_component"]) < 1e-10 and a["resid"] < 1e-9
    assert abs(a["mc_mean"] - a["exact"]) < 4 * a["mc_se"]
    assert max(abs(r + 115.2) for r in a["ratio_idet"]) < 1e-6
    assert R["full"]["min_norm"] > 44 and abs(R["full"]["max_norm"] - R["full"]["min_norm"]) < 1e-8
def test_restriction_to_W5():
    w = R["W5"]
    assert w["dim"] == 5 and w["optimiser_min"] > 44 and abs(w["max_norm"] - w["min_norm"]) < 1e-8
    assert w["odd_max"] < 1e-10 and abs(w["align"] - 1) < 1e-10
def test_representation_content_and_verdict():
    r = R["rep"]
    assert r["cas_W5"] == [6.0] and r["hom_S2W5_W5"] == 1 and r["hom_S2W5_W3"] == 0
    v = R["verdict"]
    assert v["foscolo_reproduced"] and v["W5_obstructed_everywhere"] and not v["survives_second_order"] and not v["significant"]
