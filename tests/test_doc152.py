"""Doc 152 tests (originator: Shawn Dykes): the hidden brane B in a different volume class (doc 128 open door 3)."""
import importlib.util, json, math, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc152")
R = json.load(open(os.path.join(_d, "results152.json")))
sys.path.insert(0, os.path.join(_d, "..", "doc128"))
import consistent128 as d128


def test_recorded_verdict_and_controls():
    assert R["P1"] and R["P2"] and all(R["controls"].values())
    assert R["verdict"] == "NOT_FOUND_WITHIN_F152" and R["significant"] is False


def test_other_classes_allowed_by_tadpole_and_no_stacks():
    assert R["Q1"]["n_other"] == 24 and R["Q1"]["disagree"] == 0 and R["Q1"]["stacks_excluded"]
    assert sum(not a["in_pi0_orbit"] for a in R["Q1"]["allowed"]) == 24


def test_one_other_class_tadpole_independently():
    # independent re-check of one allowed class: orbit + images sums to 2 x O6 class
    b1, C = d128.B1(); O6 = C[0] + C[1] + C[2]
    ws = [tuple(w) for w in next(a["ws"] for a in R["Q1"]["allowed"] if not a["in_pi0_orbit"])]
    tot = 0
    for k in range(3):
        wk = d128.act([np.linalg.matrix_power(d128.TH, k)] * 3, ws); tot = tot + d128.susy_orient(wk)[1] * d128.cls(wk)
        wr = d128.act(d128.REF, wk); tot = tot + d128.susy_orient(wr)[1] * d128.cls(wr)
    assert np.array_equal(tot, 2 * O6)
    vol = np.prod([d128.length(w) for w in ws]); assert abs(vol - math.sqrt(3)) < 1e-12


def test_intersections_two_ways_and_no_new_W():
    assert R["Q2"]["agree"] and R["Q2"]["new_W_at_zero_vevs"] is False
    assert R["Q2_pattern"] == {"[1, 1, 1, 1, 1, 1]": 6, "[0, 0, 0, 0, 1, 1]": 18}
    assert R["Q3"]["condensate"] is False
