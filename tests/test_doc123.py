"""Doc 123 tests: does the three-zero picture FORCE the triple-point structure? (originator: Shawn Dykes)"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc123"))
import force123 as F  # noqa: E402


def test_criteria_committed():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc123", "criteria123.json")))
    assert c["doc"] == 123 and set(c["items"]) == set("abcd")
    assert "FORCED" in c["definitions"] and "Significant only if" in c["significance_rule"]


def test_map_and_mirror():
    m = F.M1()
    assert m["pass_"] and m["intertwining_residual"] < 1e-12
    assert F.M2(300)["pass_"]


def test_a_symmetry_not_forced():
    a = F.A()
    assert a["stabilizer_of_labelled_T"] == ["id", "inv"] and not a["Z3_in_stabilizer"]
    assert a["example_sigma_symmetric"] and not a["example_has_metric_Z3"]


def test_b_angle_from_S_not_T():
    b = F.B()
    assert b["T_satisfied_for_all_beta"]
    assert len(b["SL_diagonal_solutions_in_range"]) == 1
    assert abs(b["SL_diagonal_solutions_in_range"][0] - np.pi / 3) < 1e-8


def test_c_no_scale_ends_differ():
    c = F.C()
    assert c["continuous_invariants_of_T"] == 0 and not c["ends_isomorphic"]


def test_d_intersections_choice():
    d = F.D()
    assert d["intersections"]["((1,1),(1,0),(1,0))"] == [3, 3, -3]
    assert d["intersections"]["((1,0),(1,0),(1,0))"] == [1, 1, -1]
    assert abs(d["eisenstein_norm_1_plus_e_ipi3"] - 3) < 1e-12 and abs(d["abs_1_minus_omega_sq"] - 3) < 1e-12


def test_verdict():
    r = F.run()
    assert r["verdict"]["all_tests_pass"] and not r["verdict"]["any_forced"] and not r["verdict"]["significant"]
