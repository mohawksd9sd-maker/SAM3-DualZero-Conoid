"""Doc 94 checks: can the route-4 conditions be derived; sharpened Bs -> mu mu (questions: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc94")
A = json.load(open(os.path.join(D, "results_susy94.json")))
B = json.load(open(os.path.join(D, "results_bs94.json")))


def test_dilatation_multiplier_gives_route4_conditions():
    for n, r in A["A1_dilatation_multiplier"].items():
        assert abs(r["0"]["B"]) < 1e-12                       # f_B(0) = 0
        assert abs(r["2"]["ratio"] - 1) < 1e-6                # equal area
        assert abs(r["4"]["ratio"] - 2) < 1e-6 and abs(r["6"]["ratio"] - 3) < 1e-6   # m(s) = s


def test_doc92_cutoff_is_a_mellin_multiplier():
    assert A["A1_doc92_is_s(3-s)/2"] < 1e-8


def test_dilatation_identity_numerically():
    import numpy as np
    x = np.linspace(0, 40, 400001)
    for f, fp in ((lambda x: np.exp(-x), lambda x: -np.exp(-x)), (lambda x: np.exp(-x * x), lambda x: -2 * x * np.exp(-x * x))):
        fB = -x * fp(x)
        assert abs(np.trapezoid(fB, x) - np.trapezoid(f(x), x)) < 1e-6 and abs(fB[0]) < 1e-15


def test_S4_a4_smooth_cutoffs():
    rows = A["A2_S4"]["rows"]
    for n in ("exp", "gauss", "smooth_step"):
        r = rows[n]
        assert abs(r["const_F"] / r["const_F_expected"] - 1) < 1e-3      # fermion-type cutoff keeps f0 a4
        assert abs(r["const_B"]) < 2e-4                                   # f_B(0)=0 kills the bosonic a4
        assert abs(r["dilatation"] / r["two_tr_fB"] - 1) < 1e-7          # Lambda dS/dLambda = 2 Tr f_B
    assert "bump3" not in rows                                            # C^1 cutoff: asymptotic expansion not valid (excluded, see doc)


def test_mckean_singer_kills_everything():
    for k, r in A["A3a_mckean_singer"].items():
        assert abs(r["Str"] - r["index_f0"]) < 1e-9 and r["Tr"] > 1000


def test_determinant_route_and_gauge():
    assert abs(A["A3c_zeta0_S4_scalar"] - (0.32222222 * 6 / 6 - 1)) < 1e-6 or abs(A["A3c_zeta0_S4_scalar"] + 0.67778) < 1e-4
    assert A["A4_gauge"]["sm"] == [4.0, 4.0, 4.0]
    m = A["A4_gauge"]["mssm"]; assert abs(m[0] - 4.4) < 1e-9 and m[1] == m[2] == 6.0


def test_bs_ratio_and_budget():
    assert abs(B["R_base"] - 1.0703) < 0.001
    assert 0.02 < B["sR_par"] < 0.03 and abs(B["sR"] - math.hypot(B["sR_par"], 0.3 * (B["R_base"] - 1))) < 1e-12
    assert B["structural"]["s+1"] < 1 < B["structural"]["A0"] < B["R_base"]


def test_sm_and_prediction():
    sys.path.insert(0, D)
    import bs94
    assert abs(bs94.sm_bobeth(173.1, 0.1184, 227.7, 0.0424, 0.980, 1.615) - 3.65e-9) < 1e-15
    assert abs(B["SM_recomputed"] * 1e9 - 3.686) < 0.005
    p, pe = B["prediction"]
    assert abs(p * 1e9 - 3.896) < 0.005 and abs(pe * 1e9 - 0.174) < 0.005


def test_data_comparison():
    avg, err, w = B["average"]
    assert abs(avg - 3.359) < 0.005 and abs(err - 0.239) < 0.005 and abs(sum(w) - 1) < 1e-9
    assert 1.7 < B["pulls"]["average"]["pred"] < 2.0 and B["pulls"]["average"]["pred"] < 3   # not significant
    assert abs(B["pulls"]["CMS_2023"]["pred"]) < 0.5
    assert B["HL"]["need_total_for_3sigma_vs_SM"] < B["HL"]["combined"]                  # HL-LHC alone cannot separate it from the SM
