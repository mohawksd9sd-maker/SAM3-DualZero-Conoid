"""Doc 135 tests (originator: Shawn Dykes): the tuned-coincidence slice."""
import importlib.util, os

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc135", "slice135.py")
_spec = importlib.util.spec_from_file_location("slice135", _p)
s = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s)


def test_slice_isomorphism_two_ways():
    assert s.D1()["pass_"]


def test_higgs_point_hits_brane_half_period_for_two_of_six():
    r = s.D2()
    assert r["pass_"] and r["higgs_hits_numeric"] == r["higgs_hits_F2"] == 2


def test_half_period_permutations_form_S3():
    assert s.D5()["n_distinct_perms"] == 6


def test_slice_not_selected():
    r = s.D3()
    assert r["pass_"] and r["F_T1_on_slice"] > 1e-6
