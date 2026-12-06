"""Doc 157 tests: F-part of dX and tail charge for the actual doc 122 deformation (originator: Shawn Dykes)."""
import json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc157")
sys.path.insert(0, D)
import far157 as W  # noqa: E402


def test_criteria_preregistered():
    c = json.load(open(os.path.join(D, "criteria157.json")))
    assert c["doc"] == 157 and c["committed_before_any_doc157_code"]
    assert {"T1_representation_types", "T2_linearised_torsion_of_the_bending_form", "T3_the_actual_doc_122_bending"} <= set(c["tests"])


def test_representation_types():
    r = W.T1()
    assert r["T1_pass"] and r["worst_over_points"]["xi_dot_F_over_norms"] < 1e-10
    assert r["controls_worst"]["omega1_pi7_over_omega1"] > 1e-3


def test_linearised_torsion_is_the_divergence():
    r = W.T2()
    assert r["T2_pass"]
    assert abs(r["torsion"]["gradient_a_formula"]["kappa"] - 1) < 1e-4
    assert r["torsion"]["coclosed_a_control"]["norm_z"] < 1e-6


def test_actual_bending_has_zero_monopole_charge():
    r = W.T3()
    assert r["T3_pass"]
    for p in r["planes"].values():
        assert abs(p["tail_exponent"] + 1) < 0.01
        assert abs(p["flux_single_kink_control"][-1]) > 1e3


def test_saved_results():
    r = json.load(open(os.path.join(D, "results157.json")))
    assert r["outcome"] == "F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN"
