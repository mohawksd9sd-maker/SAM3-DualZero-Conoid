"""Doc 147 tests (originator: Shawn Dykes): Dorey's constant C free - tuned double zero and non-SUSY minima."""
import importlib.util, os
import numpy as np
import mpmath as mp

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc147", "sdual147.py")
_spec = importlib.util.spec_from_file_location("sdual147", _p)
s = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s)
TAU_STAR = mp.mpc(0.38843178858445865, 0.37162637533709925)


def test_qseries_matches_doc134_theta_constants():
    for p in (0.1 + 0.4j, -0.7 + 1.3j, 0.4 + 2.5j):
        for k in s.KEYS:
            assert abs(complex(s.c134.ek(mp.mpc(p))[k]) - s.ek_q(p)[k]) < 1e-12


def test_doc134_reproduced_at_C_zero():
    assert abs(abs(s.ek_q(1j, deriv=True)["w1+w2"]) - 0.25407855598444484) < 1e-10


def test_constant_C_double_zero_only_at_strong_coupling():
    r = mp.findroot(lambda t: mp.diff(lambda z: s.c134.ek(z)["w1+w2"], t), TAU_STAR)
    C = -s.c134.ek(r)["w1+w2"]
    f = lambda z: s.c134.ek(z)["w1+w2"] + C
    assert abs(f(r)) < 1e-25 and abs(mp.diff(f, r)) < 1e-20 and abs(mp.diff(f, r, 2)) > 1
    assert float(mp.im(r)) < 1 and abs(abs(C) - 0.361219010965) < 1e-9
    # no critical point of e_w1 in a valid-coupling cell (argument principle)
    w, _ = s.winding(lambda z: s.ek_q(z, deriv=True)["w1"], -1, 1, 1.0, 6.0)
    assert round(w) == 0


def test_potential_positive_and_homogeneous():
    rng = np.random.default_rng(7)
    for C in (0.0, complex(0.0939, 0.3488)):
        fun = s.model("w1+w2", "eta^-12", C)
        for _ in range(5):
            x = s.rand_point(rng, 1j)
            V = s.V_of(fun, x)
            assert V > 0 and abs(V - s.V_bound(fun, x)[0]) < 1e-10 * V
            g = s.grad(fun, x)
            eu = sum(x[i] * g[i] + x[4 + i] * g[4 + i] for i in (1, 2, 3))
            assert abs(eu + 9 * V) < 1e-6 * V
    funb = s.model("w1+w2", "1", 0.0, W0=0.01)       # teeth: homogeneity broken
    x = s.rand_point(rng, 1j); g = s.grad(funb, x); V = s.V_of(funb, x)
    assert abs(sum(x[i] * g[i] + x[4 + i] * g[4 + i] for i in (1, 2, 3)) + 9 * V) > 1e-3 * abs(V)
