"""Doc 88 checks: boundary-plane scan, selection principles, literal spectral boundary (framework: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc88"); sys.path.insert(0, D)
S = json.load(open(os.path.join(D, "results_sum88.json")))
ST = json.load(open(os.path.join(D, "results_stau88.json")))
BC = json.load(open(os.path.join(D, "results_bc88.json")))


def test_inputs_are_pdg2026():
    i = S["inputs"]
    assert i["MH"] == [125.13, 0.11] and i["MT"] == [172.6, 0.27] and i["MW"] == [80.3625, 0.0077] and i["alpha_s"] == [0.118, 0.0009]


def test_calibration_to_doc83_is_tight():
    c = S["calib"]
    assert -2.15 < c["offset_h"] < -1.85 and c["offset_h_spread"] < 0.1 and abs(c["offset_t"]) < 0.02


def test_stau_threshold_negative_and_largest_at_light_stau():
    d = {(r["m0"], r["A0"]): r for r in ST}
    assert all(r["dMh"] < 0 for r in ST)
    assert d[(0.3, -0.6)]["dMh"] == min(r["dMh"] for r in ST) and -0.8 < d[(0.3, -0.6)]["dMh"] < -0.4
    assert all(abs(r["Mh_check"] - r["Mh75"]) < 1e-6 for r in ST)       # mh_with reproduces the doc 75 solve


def test_no_pinning_by_mh_mt():
    assert S["dchi2_max"] < 6.18                                       # 2-parameter 95 % CL: nothing excluded
    lo, hi = S["Mh_range"]
    assert hi - lo < 2.5 and lo > 123.0 and hi < 125.5
    assert all(-2.0 < r["pull_t"] < -1.0 for r in S["rows"])          # framework-level M_t tension, plane-independent
    assert all(80.340 < v < 80.346 for v in S["MW_output"].values())


def test_vacuum_metastable_everywhere_scanned():
    v = S["vacuum"]
    assert v["n_below_400"] == 0 and 400 < v["S_min"] < 700


def test_scan_lsp_and_flavour():
    s = S["scan"]
    assert s["lsp_counts"].get("stau1", 0) >= s["n_valid"] - 2
    assert s["damu_max"] < 5e-11                                      # far below the 63e-11 WP25 error: g-2 cannot select
    assert s["n_bsmumu_excluded"] > 0 and s["mA_max_excluded"] < 4000


def test_spectral_bc_coefficients_and_sign_selection():
    c = BC["coeffs_ncmssm"]
    assert abs(c["Q"] - 5 / 3) < 1e-12 and abs(c["E"] - 12 / 11) < 1e-12 and abs(c["L"] - c["H"]) < 1e-12
    assert abs(BC["A_ncmssm"]["t"] - (3 / 11 + 1 / 3 + 1 / 2)) < 1e-12
    d0 = S["spectral_bc"]["delta0"]
    assert not d0["ncmssm+"]["valid"] and not d0["higgs_doubled+"]["valid"]          # s = +1: H+- tachyon
    assert d0["ncmssm-"]["valid"] and abs(d0["ncmssm-"]["stau1"] - d0["ncmssm-"]["chi1"]) < 60   # s = -1: stau ~ bino


def test_bsmumu_conditional_region():
    b = S["bsmumu_region"]
    assert b["m0_max"] <= 0.5 and 700 < b["stau1_range"][0] and b["stau1_range"][1] < 2600
    ex = {(p[0], p[1]) for p in b["calib_points_excluded"]}
    assert (0.5, 0.0) in ex and (0.8, -0.6) in ex and (0.75, -0.2) in ex      # three of five benchmarks fail with SOFTSUSY m_A
    assert b["Mh_range_allowed"][1] < 124.5


def test_mA_and_bsmumu_controlled_by_tanb():
    M = json.load(open(os.path.join(D, "results_ma88.json")))
    a = {(r["m0"], r["A0"], r["tanb"], round(r["M12"])): r for r in M}
    m12 = round(S["scan"].get("M12", 8350)) if "M12" in S["scan"] else 8350
    lo, hi = a[(0.5, 0.0, 57.0, m12)], a[(0.5, 0.0, 61.9, m12)]
    assert lo["A"] > 1.8 * hi["A"]                                   # m_A halves over Delta tan(beta) ~ 5
    assert lo["bsmumu"] < hi["bsmumu"]
    assert a[(0.5, 0.0, 60.49, 15423)]["A"] > 1.3 * a[(0.5, 0.0, 60.49, m12)]["A"]   # doc 77 ran at the old (doc 76) scale
