"""Doc 153 tests (originator: Shawn Dykes): periodic K on flux branches, orbifold without the second Z3, N=2-sector toy."""
import json, math, os
import mpmath as mp
import sympy as sp

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc153")
R = json.load(open(os.path.join(_d, "results153.json")))


def test_controls_and_ways():
    assert R["C1"] and R["C2"] and R["C3"] and R["verdict"]["P1"] and R["verdict"]["P2"]
    assert R["verdict"]["significant"] is False


def test_monodromy_not_a_flux_shift_independent():
    # independent: Delta W has a Phi-linear term with constant coefficient; no DGKT monomial is Phi-linear
    t1, Phi, L, p, k = sp.symbols("t1 Phi L p k")
    dW = sp.expand(-2 * p * k * (2 * Phi * L + t1 * L ** 2))
    assert sp.Poly(dW, Phi, t1).coeff_monomial(Phi) == -4 * p * k * L
    assert not R["Q1"]["full_period"]["absorbed_way1"] and not R["Q1"]["half_period_mirror"]["absorbed_way1"]


def test_bgk_mixed_moduli_exist_but_do_not_couple_to_our_brane():
    q = R["Q2"]
    assert q["mixed_bgk"] == 6 and q["mixed_dgkt"] == 0 and q["n_odd_bgk"] == 6
    assert q["agree"] and q["mrz_coupling_nonzero"] is False


def test_hexagonal_z3_points_are_critical_and_rectangular_not():
    mp.mp.dps = 25
    def ln(x, y, U):
        return mp.log(abs(mp.jtheta(1, mp.pi * mp.mpc(x, y), mp.exp(1j * mp.pi * U)))) - mp.pi * y ** 2 / mp.im(U)
    U = mp.exp(1j * mp.pi / 3); x, y = (1 + mp.re(U)) / 3, mp.im(U) / 3
    gx = mp.diff(lambda s: ln(s, y, U), x); gy = mp.diff(lambda s: ln(x, s, U), y)
    assert abs(gx) < 1e-10 and abs(gy) < 1e-10
    assert R["supplementary_rectangular"]["Z3-like (1/3,1/3)"] > 0.1
