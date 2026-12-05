"""Doc 129 tests (originator: Shawn Dykes)."""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments", "doc129"))
import flux129 as f


def test_translation_triple_is_T_orbit_with_60_degree_angles():
    r = f.C0()
    assert r["pass_"] and all(r["all_SLag"])


def test_freed_witten_cancels_for_our_brane():
    assert f.C1()["pass_"]


def test_tadpole_allows_at_most_one_mobile_brane():
    r = f.C2()
    assert sorted(r["allowed_N_mobile_with_vacuum"]) == [0, 1]
    assert not r["hidden_brane_B_allowed"]


def test_no_classical_open_superpotential_and_triangle_area():
    assert f.C3()["pass_"]
    assert abs(f.C4(0.37)["area_over_3sqrt3_y2"] - 1) < 1e-9


def test_susy_ads_pins_brane_on_o6_and_reproduces_dgkt():
    M = f.Model([-3.0] * 3)
    v = math.sqrt(5); n = 0.8 * v**3
    x = np.array([0, 0, 0, 0, 0, v, v, v, n, 0.0])
    assert np.max(np.abs(M.F(x))) < 1e-10                     # analytic DGKT point with u = 0 solves all F-terms
    xu = x.copy(); xu[9] = 0.3
    assert abs(M.F(xu)[4]) > 1e-3                              # off the O6, D_Phi W = K_Phi W != 0
    assert abs(M.W(M.fields(x)).imag - 0.8 * v**3) < 1e-10     # W = (2i/15) m0 kappa_abc v^3


def test_position_mode_mass_minus_two():
    M = f.Model([-3.0] * 3)
    v = math.sqrt(5); x = np.array([0, 0, 0, 0, 0, v, v, v, 0.8 * v**3, 0.0])
    V0 = M.V(x); h = 1e-4
    Vuu = (M.V(x + np.eye(10)[9] * h) - 2 * V0 + M.V(x - np.eye(10)[9] * h)) / h**2
    Kuu = 0.25 * np.array(f.ddK_f(*x[5:]), float)[4, 4]
    assert abs(Vuu / (2 * Kuu) * (-3 / V0) + 2) < 1e-2
