"""Doc 124 tests: two-brane core reduction and far-field matching (originator: Shawn Dykes)."""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc124"))
import core124 as C  # noqa: E402


def test_criteria():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc124", "criteria124.json")))
    assert c["doc"] == 124 and set(c["outcomes"]) == {"EXISTS", "OBSTRUCTED", "INCONCLUSIVE"}


def test_reduction_cohomogeneity_three():
    r = C.R1()
    assert r["pass_"] and r["cohomogeneity_7d"] == 3 and not r["ODE_reduction"]


def test_far_field_kink_is_three_sixteenths():
    f = C.F1()
    assert f["pass_"] and abs(f["c_float"] - 3 / 16) < 1e-12 and len(f["integration_constants"]) == 2


def test_outcome():
    r = C.run()
    assert r["outcome"] == "INCONCLUSIVE" and not r["significant"]
