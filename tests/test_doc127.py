"""Doc 127 tests: toy compact embedding, flux + strip instanton (originator: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc127"))
import compact127 as M  # noqa: E402


def test_criteria():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc127", "criteria127.json")))
    assert c["doc"] == 127 and all(k in c["toy"] for k in ("A1", "A3", "A5", "A6"))


def test_compact_modulus_and_periods():
    assert M.C0()["pass_"] and abs(M.C0()["brane_volume"] - math.sqrt(3)) < 1e-12
    assert M.C1()["pass_"]


def test_eps_fixed_interior_minimum_two_ways():
    r = M.C2()
    assert r["pass_"] and abs(r["a_analytic"] - r["a_numeric"]) < 1e-10


def test_eps_dynamical_harmonic_global_susy():
    r = M.C3()
    assert r["pass_"] and abs(r["a_over_D"] - 2) < 1e-7 and min(r["hessian_eigs"]) > 0
    assert M.C3(p=3)["pass_"] and abs(M.C3(p=3)["a_over_D"] - 1.5) < 1e-7


def test_not_found_in_toy_sugra():
    assert M.C4()["k0_two_ways_agree"]


def test_verdict():
    r = M.run()
    v = r["verdict"]
    assert v["all_checks_pass"] and v["outcome"] == "INTERIOR_FOUND_CONDITIONAL"
    assert not v["r_pinned_to_pure_number"] and not v["significant"] and not v["harmonic_survives_sugra"]
    assert abs(r["C5"]["cross_ratio"] - 0.5) < 1e-9
