"""Doc 154 tests (originator: Shawn Dykes): symmetry-breaking deformations and the ALC-matching selection rule."""
import json, math, os
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc154")
R = json.load(open(os.path.join(_d, "results154.json")))


def test_recorded_rules_and_verdicts():
    assert R["P1"] and R["P2"] and R["significant"] is False
    assert R["verdict"]["Q1"] == "OBSTRUCTED_FOR_ALL_TESTED"
    assert R["verdict"]["Q2"].startswith("NOT_FOUND_WITHIN_SELECTION_RULE_UP_TO_RATE_11")


def test_generic_obstruction_constant():
    q = R["Q1a"]
    assert abs(q["ob_mean"] - 44.34050067) < 1e-6 and q["ob_std"] < 1e-10 and abs(q["way2_mean"] - 76.8) < 1e-8 and q["per_cone_ok"]


def test_traceless_square_identity_independent():
    rng = np.random.default_rng(7)
    for _ in range(50):
        A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); H = A + A.conj().T; H -= np.trace(H) / 3 * np.eye(3)
        H /= np.linalg.norm(H); H2 = H @ H; H0 = H2 - np.trace(H2) / 3 * np.eye(3)
        assert abs(np.linalg.norm(H0) ** 2 - 1 / 6) < 1e-12


def test_rate_sum_needs_seven_and_no_pair_found():
    q = R["Q2"]
    assert q["two_ways"] and q["rep_agree"] and q["C2"] and q["C3"] and q["pairs"] == [] and q["complete_below"] > 11
    # partner roots satisfy lambda_plus + lambda_minus = -7 for mu = (lam+3)(lam+4)
    for lam in (0.0, 1.0, 2.1789, 7.0):
        mu = (lam + 3) * (lam + 4); lp = (-7 + math.sqrt(1 + 4 * mu)) / 2; lm = (-7 - math.sqrt(1 + 4 * mu)) / 2
        assert abs(lp - lam) < 1e-12 and abs(lp + lm + 7) < 1e-12
