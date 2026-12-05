"""Doc 128 tests (originator: Shawn Dykes)."""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "experiments", "doc128"))
import consistent128 as c


def test_embedding_z3_and_mirror():
    b1, C = c.B1()
    assert b1["theta_maps_stacks"] == [2, 0, 1]
    assert b1["R_maps_stacks"] == [0, 2, 1]
    assert sorted(o["stack"] for o in b1["O6_planes"]) == [0, 1, 2]


def test_tadpole_and_volume_budget():
    _, C = c.B1()
    b2 = c.B2(C)
    assert b2["tadpole_two_branes"]
    assert abs(b2["min_susy_volume"] - math.sqrt(3)) < 1e-12
    assert abs(b2["max_dynamical_D6_per_orbit"] - 2) < 1e-12


def test_open_metric_dbi_scaling():
    r = []
    for S, T1 in [(1, 1), (2, 1), (1, 3)]:
        f = lambda y: c.Kfun([S, T1, 1, 1, T1 * y, 0.0])
        r.append((f(1e-4) - 2 * f(0.0) + f(-1e-4)) / 1e-8 / 4 / (T1 / S))
    assert np.ptp(r) < 1e-3


def test_strip_zero_modes():
    b4 = c.B4()
    assert b4["annulus_family_real_dim"] == 2 and b4["b1_of_S1xS2"] == 1


def test_no_asymptotically_free_hidden_group():
    assert all(b <= 0 for b in c.B5()["beta_coefficients"].values())


def test_sugra_no_susy_vacuum_and_runaway():
    x = [1.0, 1.0, 1.0, 1.0, 0.8, 0.3]
    assert c.dW(x)[5] != 0            # dW/dphiB never vanishes, while D_S W = K_S W forces W = 0
    vs = [c.V([s, 1.0, 1.0, 1.0, 0.8, 0.3])[0] for s in (1, 2, 4, 8)]
    assert all(vs[i] > vs[i + 1] > 0 for i in range(3))
