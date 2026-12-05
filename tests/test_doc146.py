"""Doc 146 tests (originator: Shawn Dykes): all-levels argument - Kronecker log lemma, G2 identity, completeness check H."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc146")
sys.path.insert(0, _d)
import alllevels146 as AL


def test_lemma_A_synthetic_kronecker_pencil():
    c = AL.control_c1()
    assert c["compatible_d0"] == 2 and c["compatible_d1"] == 3 and c["compatible_d2"] == 4   # J = d + m, m = 2
    assert c["incompatible"] is None                                                       # incompatible source: no J works


def test_H_check_has_teeth():
    c = AL.control_c2()
    assert c["flagged"] and c["Y_in_leftnull"] < 1e-10


def test_g2_identity_kappa_minus_one():
    r = AL.n1_identity(n_jets=4, seed=7)                 # (iota_X phi) ^ d psi = kappa (iota_X psi) ^ d phi for any G2 structure
    assert abs(r["kappa"] + 1) < 1e-10 and r["residual"] < 1e-10 and r["teeth_min_rel_v"] > 1e-3


def test_results_follow_criteria():
    r = json.load(open(os.path.join(_d, "results146.json")))
    assert r["originator"] == "Shawn Dykes" and r["criteria_commit"] == "2dbd1c7"
    ch = r["checks"]
    assert r["outcome"] == ("PROVEN_CONDITIONAL_ON_H" if all(ch.values()) else "NOT_PROVEN_WITHIN_APPROACH")
    assert r["outcome"] != "ALL_LEVELS_PROVEN"           # H is not proven analytically in this doc
    lg = r["log_degree"]
    assert all(lg["bound_D"][k] >= v for k, v in lg["observed"].items())


def test_root_structure_on_tested_sectors():
    r = json.load(open(os.path.join(_d, "results146.json")))["root_structure"]
    assert r["all_match"] and r["casimir_formula_ok"]    # (lam+3)(lam+4) = Casimir in all 21 tested sectors
