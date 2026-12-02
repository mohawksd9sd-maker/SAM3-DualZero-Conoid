"""Doc 83: two-loop gauge-threshold logs (gauge2l83) checks and the doc 83 unification results.
Framework: Shawn Dykes."""
import json, math, os, subprocess, sys
from fractions import Fraction as Fr
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc83")
sys.path.insert(0, D)
import gauge2l83 as G   # noqa: E402

TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]


def test_one_loop_totals():
    assert G.total("SM")[0] == [Fr(41, 10), Fr(-19, 6), Fr(-7)]
    assert G.total("MSSM")[0] == [Fr(33, 5), Fr(1), Fr(-3)]


def test_two_loop_totals_exact():
    _, BS, yS = G.total("SM"); _, BM, yM = G.total("MSSM")
    assert BS == [[Fr(199, 50), Fr(27, 10), Fr(44, 5)], [Fr(9, 10), Fr(35, 6), Fr(12)], [Fr(11, 10), Fr(9, 2), Fr(-26)]]
    assert BM == [[Fr(199, 25), Fr(27, 5), Fr(88, 5)], [Fr(9, 5), Fr(25), Fr(24)], [Fr(11, 5), Fr(9), Fr(14)]]
    assert yS == {"t": [Fr(17, 10), Fr(3, 2), Fr(2)], "b": [Fr(1, 2), Fr(3, 2), Fr(2)], "tau": [Fr(3, 2), Fr(1, 2), Fr(0)]}
    assert yM == {"t": [Fr(26, 5), Fr(6), Fr(4)], "b": [Fr(14, 5), Fr(6), Fr(4)], "tau": [Fr(18, 5), Fr(2), Fr(0)]}


def test_heavy_states_sum_to_mssm_minus_sm():
    """sum of per-state one-loop coefficients = b_MSSM - b_SM (so the logs are complete)"""
    class S:
        mQ = mU = mD = msf = msl = M1 = M2 = M3 = mu = mA = 1.0
    P, V = G.heavy_terms(S, 30.0, 0.9, 0.5, 0.4)
    tot = [sum(G.b1(f)[i] for _, f in P) for i in range(3)]
    bS, bM = G.total("SM")[0], G.total("MSSM")[0]
    assert tot == [m - s for m, s in zip(bM, bS)]


def test_check83_against_repo_rges():
    r = json.load(open(os.path.join(D, "results_check83.json")))
    assert r["max_rel_err_two_loop_SM_vs_repo"] < 1e-12
    assert r["max_rel_err_two_loop_MSSM_vs_repo"] < 1e-12
    assert r["max_rel_diff_one_loop_logs_vs_BGSS"] < 0.02   # BGSS fg is linearised in alpha


def test_all_masses_at_Q_gives_no_two_loop_log():
    class S:
        mQ = mU = mD = msf = msl = M1 = M2 = M3 = mu = mA = 1.0
    one, two = G.delta_alpha_inv(S, 30.0, (0.46, 0.64, 1.0), 0.9, 0.5, 0.4)
    assert max(abs(x) for x in two) < 1e-15
    assert abs(one[2] + 3 / (12 * math.pi)) < 1e-12 and abs(one[1] + 2 / (12 * math.pi)) < 1e-12


RES = os.path.join(D, "results_unif83.json")


def _load():
    if not os.path.exists(RES):
        pytest.skip("doc 83 runs not present")
    return {(o["tag"], o["method"]): o["res"] for o in json.load(open(RES))}


def test_results_complete_and_ok():
    R = _load()
    for m in ("full:base", "full:base@Qhalf", "full:base@Qtwo", "v4mw:base"):
        for t in TAGS:
            assert R[(t, m)]["ok"]


def test_ms_phys_fixed():
    R = _load()
    for t in TAGS:
        for m, c in (("full:base", 1.0), ("full:base@Qhalf", 0.5), ("full:base@Qtwo", 2.0)):
            r = R[(t, m)]
            assert abs(r["M_S_phys"] - r["M_S"] / c) < 1e-6 * r["M_S"]


def test_two_loop_gauge_shift_small_vs_doc82():
    R = _load()
    b82 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(ROOT, "experiments", "doc82", "results_unif82_base.json")))
           if o["method"] == "full:base"}
    for t in TAGS:
        assert abs(R[(t, "full:base")]["Mh"] - b82[t]["Mh"]) < 0.3
        assert abs(R[(t, "full:base")]["fg3"] / R[(t, "full:base")]["fg3_1L"] - 1) < 1e-3


def test_q_band_and_method_spread_vs_doc82():
    """The 2L gauge logs may shift M_h by a few tenths of a GeV; they are not a large reduction."""
    R = _load()
    for t in TAGS:
        b, h, tw, v = (R[(t, m)] for m in ("full:base", "full:base@Qhalf", "full:base@Qtwo", "v4mw:base"))
        assert -0.50 < h["Mh"] - b["Mh"] < -0.30
        assert 0.20 < tw["Mh"] - b["Mh"] < 0.40
        assert 0.70 < b["Mh"] - v["Mh"] < 1.00
        assert 10.0e3 < b["M_S_phys"] < 13.0e3
