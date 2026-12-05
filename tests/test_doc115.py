"""Doc 115 tests: non-symmetric linearisation at the SU(3)/T^2 cone and symmetry selection rules (obstr115.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc115")
subprocess.run([sys.executable, os.path.join(D, "obstr115.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_obstr115.json")))
def test_spectrum_validates_against_doc111_and_KL():
    v = R["validation"]
    assert v["nu_values"] == [12.0, 24.0, 32.0]
    assert abs(v["nk_mu12_pure_110"] - 1) < 1e-9 and abs(v["scaling_mode"] - 1) < 1e-9
    assert abs(v["gauge_rate"] - v["kl_f_rate"]) < 1e-5 and abs(v["root_1772"] - 1.772) < 1e-3
    assert abs(v["nu24_min_rate"] - 1) < 1e-6
def test_rate_windows():
    win = R["rates_in_KL_window"]
    assert sorted((w[0], round(w[2], 3), w[3]) for w in win) == [("(0, 0)", 0.0, 1), ("(1, 1)", -0.228, 8), ("(1, 1)", -0.228, 8), ("(1, 1)", 0.0, 8)]
    assert all(g[0] == "(0, 0)" for g in R["rates_in_gluing_window"])
def test_symmetry_characters():
    c = R["characters"]
    for s in ("s01", "s12", "s20"): assert c[s]["phi_sign"] == -1 and c[s]["c_NK"] == -1
    for s in ("e", "c", "c2"): assert c[s]["phi_sign"] == 1 and c[s]["c_NK"] == 1
    assert c["sigma"]["phi_sign"] == -1 and c["sigma"]["c_NK"] == 1
    assert max(R["commutation"].values()) < 1e-12
def test_flux_modes_are_standard_rep():
    h = R["H2"]
    assert h["dim"] == 2 and h["Rc_perm"] == [2, 0, 1] and h["Rc_sign"] == [1.0, 1.0, 1.0] and h["flux_sum"] == [0, 0]
def test_selection_rule_table():
    f = {x["group"].split(" (")[0].strip(): (x["preserves_phi"], x["fixed_dim"]) for x in R["fixed_dims"]}
    assert f["<R_s sigma>"] == (True, 5) and f["<R_s sigma, L_diag(1,-1,-1)>"] == (True, 3)
    assert f["<R_s sigma, L_T3>"] == (True, 2) and f["<R_s sigma, L_T3, L_Pc>"] == (True, 0)
    assert R["outer_involution_fixed_dims"] == [5]
def test_projections_and_verdict():
    p = R["projection_test"]
    assert p["max_odd"] < 1e-12 and p["dim_even"] == 5 and p["dim_odd"] == 3
    assert abs(R["schur_mc"]["mean"]) < 4 * R["schur_mc"]["se"] + 1e-3
    v = R["verdict"]
    assert v["symmetry_blocks_all"] is False and v["stabiliser_surviving"] == 5 and v["significant"] is False
