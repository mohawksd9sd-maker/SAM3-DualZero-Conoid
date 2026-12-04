"""Doc 93 checks: gravitino mass range and gravitino dark matter / BBN (questions: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc93")
R = json.load(open(os.path.join(D, "results_dm93.json")))
Q = json.load(open(os.path.join(D, "results_post93.json")))
MPBAR = 2.435e18


def test_m32_structure():
    A = R["A"]
    assert abs(A["ratio"] - A["Lambda"] / (math.sqrt(3) * MPBAR)) < 1e-12
    assert abs(A["m32_natural_7438"] - 13.10) < 0.02 and abs(A["m32_min_7438"] - 13.10 / (4 * math.pi)) < 0.01
    assert A["gmsb_N5"] > 400             # loop mediation at M_mess >= Lambda: m32 above every cosmological window ceiling (<= 357 GeV)
    assert max(abs(x) for x in A["amsb_gaugino_at_13GeV"]) < 1.0


def test_goldstino_width_and_lifetime():
    sys.path.insert(0, D); sys.path.insert(0, os.path.join(ROOT, "experiments", "doc84"))
    import dm93
    m, mG = 3511.06452, 13.10008208603726
    g = sum(dm93.width_bino(m, mG))
    assert abs(g / (m ** 5 / (48 * math.pi * mG ** 2 * MPBAR ** 2)) - 1) < 0.01
    assert abs(dm93.tau_bino(m, mG) - 0.1894) < 0.002
    bh, gs = dm93.bh_bino(m, mG)
    assert 0.17 < bh < 0.20 and 0.02 < gs < 0.04


def test_bino_delta0_window():
    b = R["B"]["base"]
    assert b["nlsp"] == "bino" and abs(b["omega_nlsp"] - 20.23) < 0.01
    assert 15 < b["variants"]["nominal"]["bbn_ceiling"] < 23 and 11 < b["variants"]["conservative"]["bbn_ceiling"] < 16
    assert abs(b["mG_ntp_max"] - 0.120 * 3511.06 / 20.232) < 0.1
    assert b["natural"]["lya_ok"] and 4 < b["natural"]["m_wdm_equiv_keV"] < 7
    q = Q["B"]["base"]
    assert abs(q["kkmt_tau01_m32"] - 9.52) < 0.05 and q["natural_in_own"] and not q["natural_in_conservative"]
    for n in ("dbqcd-15", "dtau0", "A0.5"):              # heavier-stau bino variants: natural m32 overproduces DM
        assert R["B"][n]["natural"]["f_ntp"] > 1 and not Q["B"][n]["natural_in_own"]
        assert Q["B"][n]["window_conservative"][1] > 2 * Q["B"][n]["window_conservative"][0]   # a window survives


def test_stau_points_and_freezein():
    for n in ("dbqcd+15", "dtau2", "A1.5"):
        assert Q["B"][n]["natural_in_conservative"]
    for t, c in Q["C"].items():
        assert c["natural_in"] and c["window"][1] > 30
    assert 0.7 < Q["B"]["base"]["m32_floor_freezein"] < 1.1


def test_TR_no_thermal_leptogenesis():
    assert abs(R["C"]["TR_validation"]["TR_oneloop"] / R["C"]["TR_validation"]["TR_doc84"] - 1) < 0.1
    trmax = max([r["TR_range"][1] for r in R["B"].values()] + [c["TR_window"][1] for k, c in R["C"].items() if isinstance(c, dict) and "TR_window" in c])
    assert trmax < 1e8 < 3e9
