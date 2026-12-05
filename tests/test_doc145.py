"""Doc 145 tests (originator: Shawn Dykes): the three-brane analogue - tip modes of the flag cone C(SU(3)/T^2)."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc145")
sys.path.insert(0, _d)
import flag145 as F
import stageA145 as SA
import stageB145 as SB

RA = json.load(open(os.path.join(_d, "results145_stageA.json")))
RB = json.load(open(os.path.join(_d, "results145_stageB.json")))


def test_nearly_kahler_flag_and_two_hom_routes():
    J, om, re, im = F.nk_structure(1)
    assert abs(re @ re - 4) < 1e-12
    assert np.abs(F.G.d0[3] @ im - 2 * (F.E.wedge_form(om, 2, 2) @ om)).max() < 1e-12
    V, _, cas = F.irrep(2, 2)
    assert abs(cas - 32) < 1e-9
    for k in range(5):
        a = F.homH(V, k); b = F.homH_kron(V, k)
        assert len(a) == len(b)
        if a:
            A = np.array([x.ravel() for x in a]).T; B = np.array([x.ravel() for x in b]).T
            assert np.abs(A @ np.linalg.pinv(A) - B @ np.linalg.pinv(B)).max() < 1e-10


def test_theta_series_vs_separately_coded_contour():
    rng = np.random.default_rng(3)
    ph = [SB.PHI0.astype(complex)] + [0.2 * (rng.normal(size=35) + 1j * rng.normal(size=35)) for _ in range(2)]
    c = SB.series_poly(ph, 3)
    assert np.abs(SB.theta_w2(SB.PHI0.astype(complex)) - c[0]).max() < 1e-12
    cc = SB.cauchy_coeff(ph, 3, 64, 0.3)
    assert np.abs(cc - c[3]).max() / np.abs(c[3]).max() < 1e-10


def test_stage_A_mode_list_and_selection():
    assert RA["A0_nearly_kahler"]["pass_"] and RA["A1_scan"]["pass_"]
    assert RA["A1_scan"]["complete_below_rate"] > 4
    P = RA["predictions"]
    assert P["P1"]["pass_"] and P["P2"]["pass_"] and P["P3"]["pass_"] and P["P5"]["pass_"]
    assert P["P4"]["pass_"] is False                      # disclosed: rate 1.772 in (1,1) is genuine, not gauge
    m = RA["A3_selection"]["main_mode"]
    assert m["irrep"] == "(2, 2)" and abs(m["rate"] - (-7 + 129 ** 0.5) / 2) < 1e-8 and m["genuine_u2_S3_even"] == 1
    low = RA["A3_selection"]["u2_genuine_positive"][0]
    assert low["irrep"] == "(1, 1)" and abs(low["rate"] - 1) < 1e-9 and low["genuine_u2_S3_even"] == 0   # tau-odd


def test_controls_and_foscolo():
    K = RB["controls"]
    assert all(K[k]["pass_"] for k in K)
    assert K["K3_foscolo"]["obstructed_sectors"] == ["(1, 1)"]
    assert abs(K["K3_foscolo"]["residual_11"] - (3 / 7) ** 0.5) < 1e-6


def test_main_mode_levels():
    L = RB["levels"]
    assert L["main_2"]["homogeneous"] and L["main_2"]["worst_residual"] < 1e-8 and L["main_2"]["way2"]["pass_"]
    assert RB["level2_third_route"]["main"]["agree"] and RB["level2_third_route"]["main"]["max_source_rel_diff"] < 1e-9
    for n in (3, 4):
        assert L[f"main_{n}"]["homogeneous"] and L[f"main_{n}"]["worst_residual"] < 1e-8 and L[f"main_{n}"]["way2"]["pass_"]
        s00 = L[f"main_{n}"]["sectors"]["(0, 0)"]
        assert s00["source_closed"] and s00["rhs_rel"] < 1e-10          # the (0,0) source is closed to round-off
        assert min(v["rhs_rel"] for k, v in L[f"main_{n}"]["sectors"].items() if k != "(0, 0)") > 1e-2
    assert RB["outcome"] == "SURVIVES_ORDER_4"
