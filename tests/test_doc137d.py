"""Doc 137d tests (originator: Shawn Dykes): third-order survival of the rate-1 tip mode."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137d")
sys.path.insert(0, _d)
import third137d as T
import taylor137d as TX


def test_exact_theta_derivatives_two_ways():
    P = T.PHI0; v = np.random.default_rng(5).normal(size=35)
    s = TX.series(P, v, 3)
    assert np.abs(s[0] - T.A.Theta(P)).max() < 1e-12
    f = lambda t: T.A.Theta(P + t * v); h = 1e-4
    fd1 = (f(h) - f(-h)) / (2 * h)
    assert np.abs(s[1] - fd1).max() / np.abs(fd1).max() < 1e-6
    assert np.abs(TX.d3_exact(P, P) + 8 / 27 * s[0]).max() < 1e-10       # homogeneity of degree 4/3
    assert np.abs(TX.d3_exact(P, v) - T.d3dir_rich(v, 2e-2)).max() / np.abs(TX.d3_exact(P, v)).max() < 1e-3


def test_intertwiner_and_cyclic_module():
    V, _, _ = T.R.irrep(0, 2); tens, dT = T.nk.tensor(V["f"], 14, V["f"], 14)
    v0 = T.R.null(np.vstack([V["f"](X) for X in T.R.CS]))[:, 0]
    Sc = T.cyclic(tens, np.kron(v0, v0))
    inv = max(float(np.abs(tens(X) @ Sc - Sc @ (Sc.conj().T @ tens(X) @ Sc)).max()) for X in T.G.all)
    assert inv < 1e-10
    parts = [p for p in T.decompose(tens, dT) if p[2] == (2, 0)]
    W = T.nk.rep_from(tens, parts[0][1])
    T.intertwiner(W["f"], V["f"], 14)        # asserts residual < 1e-8


def test_recorded_outcome():
    r = json.load(open(os.path.join(_d, "results137d.json")))
    assert r["outcome"] == "SURVIVES_THIRD_ORDER"
    assert all(r[k]["pass_"] for k in ("D0", "D1", "D2", "D3"))
    s22 = r["D4"]["sectors"]["(2, 2)"]["dirs"][0]
    assert s22["residual_lstsq"] < 1e-8 and s22["residual_leftnull"] < 1e-8 and s22["source_norm"] > 1e-3
    assert r["D3"]["teeth"]
