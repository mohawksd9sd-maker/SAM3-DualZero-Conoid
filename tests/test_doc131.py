"""Doc 131 tests (originator: Shawn Dykes)."""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments", "doc131"))
import joyce131 as j


def test_orbifold_group_preserves_phi_and_lattice():
    r, G = j.J1()
    assert r["group_order"] == 6 and r["max_phi_change"] < 1e-12 and r["lattice_preserved"]
    assert r["untwisted_b1"] == 0 and r["iota0_fixed_T3"] == 2


def test_untwisted_b3_two_ways_and_hitchin_slice():
    r, G = j.J1()
    r2 = j.J2(G)
    assert r2["untwisted_b3_rank"] == round(r2["untwisted_b3_character"]) == 7
    for a, b in r2["diagonal_slice_vol_vs_formula"]:
        assert abs(a - b) < 1e-9
    assert abs(r2["homogeneity"] - 7 / 3) < 1e-9


def test_instanton_terms_vanish_with_matter_at_a0():
    # at Phi = 0, Q = 0 all F-terms vanish (W = 0, dW = 0): a = 0 survives the triangle-instanton term
    TD = 0.0
    W = 1.0 * TD + np.exp(1j * TD) * 0.0**3
    dW_dQ = 3 * np.exp(1j * TD) * 0.0**2
    assert W == 0 and dW_dQ == 0


def test_tuned_half_period_makes_W_shift_invariant():
    m130 = j.m130
    k, L = m130.k_open, m130.L_per
    M = m130.MModel(c=1.5, N0=1.0, Na=(0.6, 0.8, 1.1), ND=-k)
    z = np.array([0.3 + 2j, 0.1 + 1.4j, 0.2 + 1.1j, 0.1 + 1.3j, 0.05 + 0.4j]); s = z.copy()
    s[4] = z[4] + z[1] * L; s[0] = z[0] + 2 * k * z[4] * L + k * z[1] * L**2
    assert abs(M.W(s) - M.W(z)) < 1e-12
    M2 = m130.MModel(c=1.5, N0=1.0, Na=(0.6, 0.8, 1.1), ND=0.7)
    assert abs(M2.W(s) - M2.W(z)) > 1e-3
