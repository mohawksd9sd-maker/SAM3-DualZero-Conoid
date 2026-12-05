"""Doc 137b tests (originator: Shawn Dykes): rate-2 G2 deformations of the Atiyah-Witten cone C(CP3)."""
import importlib.util, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137b")
sys.path.insert(0, _d)
_spec = importlib.util.spec_from_file_location("rate2_137b", os.path.join(_d, "rate2_137b.py"))
c = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(c)


def test_nearly_kahler_normalisation_two_ways():
    J, om, re, im = c.nk.nk_structure(1)
    assert abs(re @ re - 4) < 1e-10
    assert np.abs(c.G.d0[3] @ im - 2 * (c.E.wedge_form(om, 2, 2) @ om)).max() < 1e-10
    V, lab, cas = c.irrep(0, 1)
    assert lab == (1, 0) and abs(c.analyse(V, [])["lap0"][0] - 8) < 1e-8


def test_rate2_modes_are_pure_gauge_two_ways():
    V, lab, cas = c.irrep(2, 1)
    r = c.analyse(V, [2.0])["rates"][2.0]
    assert r["S_eig"] == r["S_sys"] == 1 and r["gauge_w1"] == r["gauge_w2"] == 1


def test_kl_negative_rate_mode_is_gauge():
    V, lab, cas = c.irrep(2, 0)
    a = c.analyse(V)
    neg = [r for lam, r in a["rates"].items() if -3 < lam < 0 and r["S_sys"]]
    assert neg and all(r["genuine_w1"] == 0 for r in neg)


def test_rate1_mode_in_14_is_genuine_and_symmetric():
    V, lab, cas = c.irrep(0, 2)
    assert lab == (2, 0)
    r = c.analyse(V, [1.0])["rates"][1.0]
    assert r["genuine_w1"] == r["genuine_w2"] == 1
    assert c.inv_counts(V) == (1, 1)


def test_completeness_bound():
    t, pmin, chk = c.weitzenbock()
    assert abs(t - 4) < 1e-9 and pmin > -1e-9
    assert c.cas_threshold(30.0, t, pmin) < 68
