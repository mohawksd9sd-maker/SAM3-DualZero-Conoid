"""Doc 149 tests (originator: Shawn Dykes): unequal sizes with the Z3 broken in doc 114's flux-balance toy.
Reads the recorded results and re-checks the key claims with small independent code (no LP, no doc 149 import)."""
import itertools, json, os
from fractions import Fraction as Fr
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc149")
R = json.load(open(os.path.join(_d, "results149.json")))
W = [(0, -1), (-1, 0), (1, 1)]


def _positive_kernel(vecs):
    # brute-force search for a strictly positive integer solution with entries 1..6 (enough for these small lattices)
    for C in itertools.product(range(1, 7), repeat=len(vecs)):
        if sum(c * v[0] for c, v in zip(C, vecs)) == 0 and sum(c * v[1] for c, v in zip(C, vecs)) == 0:
            yield C


def test_controls_and_pass_rules_recorded():
    assert R["W"] == [list(w) for w in W] and R["group_order"] == 12
    assert all(R["controls"].values()) and R["P1"] and R["P2"] and R["P3"]
    assert R["significant"] is False


def test_three_arms_orientation_preserving_only_equal_sizes():
    # doc 114 toy with Z3 dropped: every type assignment, only orientation-preserving (Weyl) maps -> W vectors only
    for t in itertools.product(range(3), repeat=3):
        sols = list(_positive_kernel([W[i] for i in t]))
        assert all(len(set(C)) == 1 for C in sols)
    assert R["Q1"]["unequal_without_flip"] == 0 and R["Q1"]["unequal_noncollinear"] == 0


def test_orientation_flip_gives_collinear_unequal_family():
    sols = list(_positive_kernel([(0, -1), (0, -1), (0, 1)]))
    assert (1, 2, 3) in sols and R["Q1"]["unequal"] == 3888 and R["Q1"]["disagree"] == 0


def test_four_arms_unequal_and_family_dims():
    sols = list(_positive_kernel([W[0], W[1], W[2], W[0]]))
    assert (1, 3, 3, 2) in sols
    assert {k: v["max_family_dim"] for k, v in R["Q2"].items()} == {"4": 2, "5": 3, "6": 4}


def test_cost_of_breaking_is_quadratic():
    assert abs(R["Q4"]["slope"] - 2) < 0.02 and R["Q4"]["zero"] < 1e-25 and R["Q4"]["ways_rel"] < 1e-10
