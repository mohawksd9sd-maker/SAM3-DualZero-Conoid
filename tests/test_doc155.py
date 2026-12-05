"""Doc 155 tests (originator: Shawn Dykes): interactions in the volume at O(eps^2) and O(eps^3)."""
import json, math, os

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc155")
R = json.load(open(os.path.join(_d, "results155.json")))


def test_rules_and_verdicts():
    assert R["P1"] and R["P2"] and R["significant"] is False
    assert R["verdict"] == {"Q0": "FLAT_THROUGH_EPS2", "Q1": "REGULATOR_ONLY", "Q2": "PARKED",
                            "overall": "NO_INTERACTION_FOUND_THROUGH_EPS2_AND_IN_THE_EPS3_BENDING_PART; EPS3_H2_PART_PARKED"}


def test_eps2_mc_matches_shell_formula():
    for r in R["Q0"]["rows"]:
        assert abs(r["z"]) < 4


def test_eps3_bending_is_regulator_only():
    q = R["Q1"]
    assert q["comoving_zero"] and q["regulator_dependent"] and q["C2_max_diff"] == 0.0
    for r in q["rows"]:
        assert abs(r["z"]) < 4 and r["comoving"] == [0.0, 0.0]


def test_doc126_rerun_identical():
    assert R["C3"]["identical"]


def test_shell_formula_quadratic_in_offset():
    # Newton: int_{|y|<P} 1/|y - n| d^3y = 2 pi (P^2 - |n|^2/3) for |n| < P (closed form, checked at two offsets)
    from scipy.integrate import quad
    for m in (0.2, 0.7):
        f = lambda r: quad(lambda u: 2 * math.pi * r * r / math.sqrt(r * r + m * m - 2 * r * m * u), -1, 1, epsabs=1e-13, epsrel=1e-12)[0]
        v = quad(f, 0, 1.0, points=[m], limit=200, epsabs=1e-12, epsrel=1e-12)[0]
        assert abs(v - 2 * math.pi * (1 - m * m / 3)) < 1e-7
