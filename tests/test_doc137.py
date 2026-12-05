"""Doc 137 tests (originator: Shawn Dykes): E1 proper, the ALC two-brane crossing."""
import importlib.util, os

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137", "alc137.py")
_spec = importlib.util.spec_from_file_location("alc137", _p)
c = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(c)


def test_cohomogeneity_three_no_ode():
    r = c.R1()
    assert r["pass_"] and r["cohomogeneity_on_cone"] == 3 and r["independent_invariants_on_CP3"] == [2]


def test_outside_fhn_alc_class():
    assert c.R2()["pass_"]


def test_finite_circle_mode_rate_two():
    r = c.R3()
    assert r["pass_"] and abs(r["TN_rel_dev_slope_in_r"] - 2) < 1e-3


def test_matching_condition_open():
    assert c.R4()["decided"] is False


def test_nothing_paid_started():
    assert c.R5()["started_paid"] is False
