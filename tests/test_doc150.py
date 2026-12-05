"""Doc 150 tests (originator: Shawn Dykes): lower-symmetry classes of doc 113 - Bochner at cone points."""
import json, os
import sympy as sp

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc150")
R = json.load(open(os.path.join(_d, "results150.json")))


def test_recorded_pass_rules_and_verdict():
    assert R["P1"] and R["P2"] and R["N1"]["pass_"] and R["N2_pass"] and R["N3_pass"]
    assert R["verdict"].startswith("CONTINUOUS_CLASSES_EMPTY_PROVEN_CONDITIONAL_ON_A1") and "DISCRETE_CLASSES_PARKED_HEAVY" in R["verdict"]
    assert R["significant"] is False


def test_boundary_flux_vanishes_like_r7_symbolically():
    # independent symbolic check: flag cone a_i = t and sine-cone a_i = sin t, <|X|^2> = (1/4) sum a_i^2
    t = sp.symbols("t", positive=True)
    for a in (t, sp.sin(t)):
        B = sp.Rational(1, 2) * (a ** 3) ** 2 * sp.diff(sp.Rational(3, 4) * a ** 2, t)
        lead = sp.series(B, t, 0, 9).removeO()
        assert sp.Poly(lead, t).monoms()[-1] == (7,)


def test_bryant_salamon_flux_grows_at_infinity_control():
    b = sp.symbols("b", positive=True)
    a1 = sp.sqrt(b ** 2 - 1 / b ** 2)
    B = sp.Rational(1, 2) * (a1 * b * b) ** 2 * (a1 / b) * sp.diff(sp.Rational(1, 4) * (a1 ** 2 + 2 * b ** 2), b)
    assert sp.limit(B / b ** 7, b, sp.oo) == sp.Rational(3, 4)
    assert R["C1"] and abs(R["N2"]["BS_infinity"]["slope"] - 7) < 0.05


def test_discrete_classes_memory_costing():
    assert R["Q2_mem_GB"]["16"] > 16 and R["Q2_mem_GB"]["8"] < 1
