"""Doc 161 tests: F x non-F cross terms in Lemma 4.75, and linear F / parallel coupling (originator: Shawn Dykes)."""
import json, os, sys, math
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc161")
sys.path.insert(0, D)
import far161 as W  # noqa: E402


def test_criteria_preregistered():
    c = json.load(open(os.path.join(D, "criteria161.json")))
    assert c["doc"] == 161 and c["committed_before_any_doc161_code"]
    assert {"C1_algebraic_vanishing", "C2_linear_coupling", "C3_boundary_cross_terms"} <= set(c["tests"])
    assert "no_eps2" in c["rules"]


def test_algebraic_vanishing():
    r = W.C1()
    assert r["C1_pass"]
    assert r["identity_rel_err_random_beta"] < 1e-10
    assert r["beta_omega_and_inner_F_omega_max"] < 1e-10


def test_no_linear_mixing():
    r = W.C2()
    assert r["C2_pass"]
    assert r["lap_linearity_rel"] < 1e-6
    assert r["control_scalar_reduction_fails_rel"] > 0.05
    assert r["control_theta_sum_vs_F_alone_rel"] > 0.05


def test_dX_formula_and_stokes_identity_pointwise():
    p = W.F156.rand_points(1, seed=9, dim=7)[0]
    assert W.check_dX_formula(W.derivs_S1, p) < 1e-6
    A, S = W.fields_A(p), W.fields_S(p, W.derivs_S1)
    six = lambda q: W.beta_Theta_dX(W.fields_A(q), W.fields_S(q, W.derivs_S1), q)
    d6 = W.ENG7.d(six, 6)(p)
    seven = W.F156.wedge(A["zeta"], 5, S["dX"], 2, 7)
    assert W.F156.relmax(d6, seven) < 1e-4


def test_saved_results():
    r = json.load(open(os.path.join(D, "results161.json")))
    assert r["outcome"] == "CROSS_TERMS_VANISH_NO_LINEAR_MIXING"
    assert r["C3_full"]["C3_full_pass"] and r["C3_full"]["FF_control_does_not_vanish"]
    sl = r["C3_full"]["pairs"]["A_monopole__S2_harmonic_tail"]["slopes"]["Theta_F_dX_S"]
    assert sl["total"] <= -0.5 and sl["abs_Rlast"] < sl["abs_R10"]
    ff = r["C3_full"]["pairs"]["A_monopole__FF_control"]["slopes"]["Theta_F_dX_S"]
    assert ff["abs_Rlast"] > ff["abs_R10"]
