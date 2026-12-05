"""Doc 137c tests (originator: Shawn Dykes): second-order survival of the rate-1 tip mode."""
import importlib.util, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc137c")
sys.path.insert(0, _d)
_spec = importlib.util.spec_from_file_location("second137c", os.path.join(_d, "second137c.py"))
c = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(c)
_main = {}


def _run():
    if "m" not in _main:
        _main["m"] = c.run_mode(0, 2, 1.0, "rate-1")
    return _main["m"]


def test_theta_prime_type_eigenvalues():
    f0, D1, H, errs = c.theta_derivs()
    star3 = np.array([c.A.hodge(np.eye(35)[i], 3, np.eye(7)) for i in range(35)]).T
    ev = sorted(np.round(np.linalg.eigvals(np.linalg.solve(star3, D1)).real, 4))
    assert ev.count(-1.0) == 27 and ev.count(1.0) == 7 and ev.count(1.3333) == 1 and max(errs) < 1e-5


def test_rate1_mode_is_first_order_torsion_free_two_ways():
    assert _run()["first_order"]["pass_"]


def test_rate1_mode_survives_second_order():
    m = _run()
    assert abs(m["v0v0_norm_covered"] - 1) < 1e-8
    assert c.ok(m["second_order"])
    assert any(min(r["random_source_residuals"]) > 1e-6 for r in m["second_order"].values())
