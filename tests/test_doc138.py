"""Doc 138 tests (originator: Shawn Dykes): dynamical selection of the T0 = T1 slice."""
import importlib.util, json, os, sys

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc138")
sys.path.insert(0, _d)
_spec = importlib.util.spec_from_file_location("select138", os.path.join(_d, "select138.py"))
s = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s)


def test_no_kahler_isometry_fixes_slice_two_ways():
    r = s.S1()
    assert r["way1"] and r["way2"] and r["selection_found"] is False


def test_normal_gradient_nonzero_and_control_zero():
    r = s.S2(npts=2, n_mp=1)
    assert r["control_ok"] and r["two_ways_agree"]
    assert not any(r["selection_found"].values())


def test_half_period_critical_only_when_tuned():
    r = s.S4(npts=1)
    assert r["control_tuned_ok"] and r["two_ways_agree"]


def test_recorded_results_consistent():
    res = json.load(open(os.path.join(_d, "results138.json")))
    assert res["outcome"] == "SELECTION_NOT_FOUND_WITHIN_TESTED_FRAMEWORKS"
    assert res["S3S5"]["n_vacua"] == 0
    ex = json.load(open(os.path.join(_d, "extra138.json")))
    p = ex["points"][0]
    assert p["d_fd"] > 0.05 and p["rel_np"] < 1e-6 and p["rel_mp"] < 1e-6
