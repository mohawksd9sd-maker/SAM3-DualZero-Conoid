"""Doc 151 tests: two-weight test on the brane-tube model and doc 122 Q4 tube boundary terms (originator: Shawn Dykes)."""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc151")
sys.path.insert(0, D)
import twoweight151 as W  # noqa: E402


def test_criteria_preregistered():
    c = json.load(open(os.path.join(D, "criteria151.json")))
    assert c["doc"] == 151 and c["committed_before_any_doc151_code"]
    assert {"T1_face_roots_and_corner_rule", "T2_decaying_harmonic_functions_on_the_face", "T3_tube_boundary_terms"} <= set(c["tests"])


def test_corner_rule_and_count():
    r = W.T1()
    assert r["pass_"]
    for name, m in (("m1_translation", 1), ("m2_tilt", 2), ("m3", 3)):
        assert abs(r[name]["mu_quad"] - (m - 1)) < 0.01 and abs(r[name]["nu_quad"] - (m - 3)) < 0.01
    assert r["control_nonharmonic_t1^4"]["max_rel_dev_quad_vs_closed"] > 1e-2
    assert r["roots"]["in_window"] == [0] and r["roots"]["count_total"] == 9


def test_quadrature_matches_closed_form_for_translation():
    t0, y = np.array([3.0, -1.0, 2.0]), np.array([0.2, 0.5, -0.4])
    nf = W.PROFILES["m1_translation"][1]
    assert abs(W.dh_quadrature(t0, y, nf) - W.dh_closed(t0, y, nf)) < 1e-10


def test_face_fading_and_tube_terms():
    r = W.T2T3()
    assert r["T2_pass"] and r["T3_pass"] and r["flat_control_pass"] and r["AC_control_pass"]


def test_saved_results():
    r = json.load(open(os.path.join(D, "results151.json")))
    assert r["outcome"] == "WINDOW_EXISTS_AND_TUBE_TERMS_VANISH"
