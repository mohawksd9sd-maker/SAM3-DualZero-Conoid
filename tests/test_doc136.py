"""Doc 136 tests (originator: Shawn Dykes): E1, the backreacted two-brane crossing in the conical regime."""
import importlib.util, os

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc136", "crossing136.py")
_spec = importlib.util.spec_from_file_location("crossing136", _p)
c = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(c)


def test_aw_fixed_set_is_two_R3():
    r = c.X1()
    assert r["pass_"] and r["cones_span_R6"] == 6


def test_centraliser_is_u1_x_sp1():
    assert c.X2()["centraliser_dim"] == 4


def test_supersymmetric_60_degree_angles_two_ways():
    assert c.X3()["pass_"]


def test_probe_branches_match_cone_and_smoothing():
    r = c.X4()
    assert r["pass_"] and abs(r["turning_point_b_over_kappa"] - 0.91) < 0.01
