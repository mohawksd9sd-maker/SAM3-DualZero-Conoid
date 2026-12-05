"""Doc 137e tests (originator: Shawn Dykes): fourth-order survival of the rate-1 tip mode, level 4."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137e")
sys.path.insert(0, _d)
import core137e as C
import way2137e as W2


def test_power_series_along_polynomial_path_two_ways():
    rng = np.random.default_rng(0)
    ph = [C.PHI0] + [0.3 * rng.normal(size=35) for _ in range(3)]
    c = C.series_poly(ph, 4)
    errs = []
    for t in (1e-2, 5e-3):
        ex = C.A.Theta(sum(t ** k * p for k, p in enumerate(ph)))
        errs.append(np.abs(ex - sum(t ** k * c[k] for k in range(5))).max())
    assert errs[0] / errs[1] > 20                     # O(t^5) remainder
    phc = [C.PHI0] + [0.3 * (rng.normal(size=35) + 1j * rng.normal(size=35)) for _ in range(3)]
    cc = C.series_poly(phc, 4)
    fd = W2.coef_fd(phc, 4)                           # mpmath finite differences, independent code
    assert np.abs(fd - cc[4]).max() / np.abs(cc[4]).max() < 1e-12


def test_fast_homH_matches_doc137b():
    for pq in [(0, 2), (4, 0)]:
        V = C.irrep_by_pq(*pq)["V"]
        for k in range(6):
            b1 = C.nk.homH(V, k); b2 = C.homH_fast(V, k)
            assert len(b1) == len(b2)
            if b1:
                P1 = sum(np.einsum('ij,kl->ijkl', B, B.conj()) for B in b1); P2 = sum(np.einsum('ij,kl->ijkl', B, B.conj()) for B in b2)
                assert np.abs(P1 - P2).max() < 1e-9


def test_level4_results_follow_criteria():
    r = json.load(open(os.path.join(_d, "results137e_level4.json")))
    assert r["criteria_commit"] == "308f18e"
    sec = r["main_level"]["sectors"]
    hom = all(v["residual_lstsq"] < 1e-8 and v["residual_leftnull"] < 1e-8 for v in sec.values())
    assert r["main_level"]["homogeneous_solvable"] == hom
    checks = [r["E0_homH_check"]["pass_"], r["E0_validation"]["pass_"], r["way2"]["agree"], r["controls_gauge_modes"]["pass_"],
              r["control_gauge_shift"]["pass_"], r["control_random_sources"]["pass_"]]
    if all(checks) and hom:
        assert r["outcome"] == "SURVIVES_ORDER_4"
    if not all(checks):
        assert r["outcome"] == "UNDETERMINED"
    # disclosed deviation: only the literal doc-137c comparison may fail, and only if the exact-derivative rerun agrees
    others = checks[:1] + checks[2:]
    if all(others) and r["E0_validation"].get("pass_with_exact_reference"):
        log = all((v["residual_lstsq"] < 1e-8 and v["residual_leftnull"] < 1e-8) or (v.get("log_residual_lstsq", 1) < 1e-8 and v.get("log_residual_leftnull", 1) < 1e-8)
                  for v in sec.values())
        assert r["outcome_with_disclosed_deviation"] == ("SURVIVES_ORDER_4" if hom else "SURVIVES_WITH_LOG_4" if log else "OBSTRUCTION_FOUND_AT_ORDER_4")
