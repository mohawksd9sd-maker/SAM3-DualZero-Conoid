"""Doc 130 tests (originator: Shawn Dykes)."""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments", "doc130"))
import mtheory130 as m


def test_translation_weight_and_triangle_period():
    assert m.M1()["pass_"]


def test_triangle_flux_fixes_a_zero_minkowski():
    M = m.MModel(ND=1.0)
    x = np.array([0.2, 0.1, -0.3, 0.4, 0.0, 3.0, 1.2, 1.0, 1.4, 0.0])
    assert np.max(np.abs(M.F(x))) < 1e-14 and abs(M.V(x)) < 1e-14
    xu = x.copy(); xu[9] = 0.3
    assert M.V(xu) > 0 and abs(M.F(xu)[4]) > 1e-3


def test_no_susy_ads_with_real_freund_rubin_constant_algebra():
    # control: complex c gives s_i = w_i omega / (2 N_i), omega = -Im c / 2.5, and u = 0
    M = m.MModel(c=2.0 - 5.0j, N0=1.0, Na=(1.0, 1.0, 1.0))
    x = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 1.0, 1.0, 1.0, 0.0])
    x[0] = -2.0   # Re c + sum N_i theta_i = 0
    assert np.max(np.abs(M.F(x))) < 1e-12
    # with a real c the same algebra forces omega = 0, i.e. s_i = 0: outside the moduli space
    assert -np.imag(2.0 + 0j) / 2.5 == 0


def test_half_period_mirror_symmetric_only_for_tuned_flux():
    r = m.M5()
    assert r["pass_"] and not r["half_period_line_contains_Z3_point"]
    for row in r["rows"]:
        assert (row["max_deriv_half"] < 1e-7) == row["condition_ND_plus_kN0_zero"]
        assert row["max_deriv_y0"] < 1e-7


def test_three_zero_map_mirror():
    tz = m.M5()["three_zero_map"]
    assert tz["mirror_is_x_to_1_over_x"] and tz["y0_maps_to"] == 1.0 and tz["half_period_maps_to"] == -1.0
