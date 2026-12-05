"""Doc 137f tests (originator: Shawn Dykes): level 5 of the rate-1 tip mode with a log-carrying (polyhomogeneous) ansatz."""
import json, os, sys, tempfile
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137f")
os.environ.setdefault("WORK137F", tempfile.mkdtemp(prefix="w137f_"))
os.environ.setdefault("WORK137E", tempfile.mkdtemp(prefix="w137e_"))
sys.path.insert(0, _d)
import level137f as LF


def test_dlam_operator_is_the_lambda_derivative():
    # d(r^lam L^j a) = r^lam L^j d_lam a + j r^lam L^(j-1) (d/dlam d_lam) a ; d_lam is affine in lam
    rng = np.random.default_rng(1)
    d = {2: rng.normal(size=(4, 3)), 3: rng.normal(size=(5, 4))}
    D = lambda lam: LF.S2.d_cone(d, 3, lam, 3, 4)
    Dp = LF.S2.d_cone_dlam(d, 3, 3, 4)
    for lam in (1.0, 5.0, 2.3):
        assert np.abs((D(lam + 1e-3) - D(lam - 1e-3)) / 2e-3 - Dp).max() < 1e-9


def test_stacked_log_system_recovers_a_known_log_solution():
    # synthetic op with nz = 0, D4 = I, D4' = 0: rhs_j = -s_j; s built from a known (x0, x1)
    rng = np.random.default_rng(2)
    m, n = 9, 5
    M = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n)); Mp = rng.normal(size=(m, n))
    op = dict(M=M, Mp=Mp, D4=np.eye(m), D4p=np.zeros((m, m)), nz=0)
    x0, x1 = rng.normal(size=n) + 0j, rng.normal(size=n) + 0j
    s1 = -(M @ x1); s0 = -(M @ x0 + Mp @ x1)
    r1, xs, _, _ = LF.solve_log(op, [s0, s1], 1)
    assert r1["residual_lstsq"] < 1e-12 and r1["residual_leftnull"] < 1e-12
    assert np.abs(xs[1] - x1).max() < 1e-10 and np.abs(xs[0] - x0).max() < 1e-10
    r0, *_ = LF.solve_log(op, [s0, s1], 0)            # no log term allowed: must fail (log teeth)
    assert r0["residual_lstsq"] > 1e-6


def test_L_interpolation_and_degree():
    Ls = LF.LNODES_A
    c = [np.full((2, 3), 0.7), np.full((2, 3), -0.2)]
    F = [c[0] + L * c[1] for L in Ls]
    co = LF.interp(F, Ls)
    assert np.abs(co[0] - c[0]).max() < 1e-13 and np.abs(co[1] - c[1]).max() < 1e-13
    assert max(np.abs(x).max() for x in co[2:]) < 1e-13


def test_level5_results_follow_criteria():
    r = json.load(open(os.path.join(_d, "results137f_level5.json")))
    assert r["criteria_commit"] == "cad8660" and r["originator"] == "Shawn Dykes"
    ch = r["checks"]; dS = r["degree"]["dS_way1"]
    Js = r["levels"]["5"]["sectors"]
    assert all(r["way2"]["sectors"][k]["J_min_way2"] == v["J_min"] for k, v in Js.items())      # the two ways agree on every sector
    Jm = [v["J_min"] for v in Js.values()]
    if not all(ch.values()):
        assert r["outcome"] == "UNDETERMINED"
    elif all(j == dS for j in Jm):
        assert r["outcome"] == "SURVIVES_ORDER_5"
    elif all(j is not None for j in Jm):
        assert r["outcome"] == "SURVIVES_ORDER_5_WITH_NEW_LOG"
    else:
        assert r["outcome"] == "OBSTRUCTION_FOUND_AT_ORDER_5"
    for v in Js.values():                               # sector status thresholds as pre-registered
        rr = v[f"J{dS}"]
        if v["J_min"] == dS:
            assert rr["residual_lstsq"] < 1e-8 and rr["residual_leftnull"] < 1e-8
