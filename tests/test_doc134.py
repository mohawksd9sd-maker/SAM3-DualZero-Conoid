"""Doc 134 tests (originator: Shawn Dykes): Dorey's additive constant and the W = 0 vacuum."""
import importlib.util, os
import numpy as np
import mpmath as mp

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc134", "constant134.py")
_spec = importlib.util.spec_from_file_location("constant134", _p)
c = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(c)


def test_modularity_fixes_C_to_zero():
    r = c.C1()
    assert r["pass_"] and r["C_fixed"] == 0 and r["dim_M2"] == 0


def test_zeros_only_at_j1728_and_simple():
    r = c.C2()
    assert r["pass_"] and r["root_at_i"][0]["k"] == "w1+w2"


def test_F_T0_nonzero_at_the_W_zero_point():
    T = [mp.mpc(0, 1), mp.mpc(0.2, 2), mp.mpc(-0.1, 1.5), mp.mpc(0.3, 3)]
    x = np.array([float(mp.re(t)) for t in T] + [float(mp.im(t)) for t in T])
    F, w = c.Fterms(c.make_W("w1+w2", "1", 1.0), x)
    assert abs(w) < 1e-20 and np.max(np.abs(F)) > 1e-3


def test_higgs_W_zero_point_not_susy():
    assert c.C5()["pass_"]
