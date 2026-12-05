"""Doc 144 tests (originator: Shawn Dykes): the fourth point - symmetric criticality over the full affine normaliser of the
DGKT orientifold, the brane-circle monodromy, the method check, and the drift test of the off-mirror census vacua."""
import importlib.util, json, os, sys
from fractions import Fraction as Fr
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc144")
sys.path.insert(0, _d)


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(_d, name + ".py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod


a1 = _load("a1_normaliser144")


def test_gamma_generated_by_dgkt_generators_has_54_elements_with_three_pure_translations():
    assert len(a1.GAMMA) == 54
    tr = sorted(tuple(int(v) for v in g[1]) for g in a1.GAMMA if np.array_equal(g[0], np.eye(6, dtype=int)))
    assert tr == [(0,) * 6, (2,) * 6, (4,) * 6]


def test_known_symmetries_are_in_the_normaliser():
    # control: T, Q, sigma-free part and the Z3-point translation (p, 0, 0) must survive; a 1/2-lattice shift must not
    s1 = set(a1.way1())
    assert ((0, 1, 2), (0, 0, 0), (0,) * 6) in s1
    assert ((0, 1, 2), (0, 0, 0), (2, 2, 0, 0, 0, 0)) in s1
    assert ((0, 1, 2), (0, 0, 0), (3, 0, 0, 0, 0, 0)) not in s1


def test_normaliser_two_ways_and_knob_action_has_no_fractional_shift():
    r = a1.run()
    assert r["pass_"] and r["ways_agree"] and r["n_survivors_way1"] == 1458 and r["normaliser_mod_gamma"] == 27
    assert not r["new_symmetric_point"]
    for k in r["knob_maps_t1_count"]:
        assert k.endswith("+ 0")


def test_knob_exact_reduction_of_sigma_like_map_flips_sign():
    red = a1.knob_exact((0, 1, 2), (0, 0, 0), (0,) * 6)
    signs = {row[0][2] for row in red}
    assert signs == {1, -1} and all(row[0][3] == Fr(0) for row in red)


def test_monodromy_symbolic_and_controls():
    m = _load("a23_monodromy144")
    s = m.A2_symbolic()
    for k in ("full_period", "half_period_mirror"):
        assert s[k]["Im_dN_matches_required"] and s[k]["Delta_W_DGKT_zero_only_if_p0"]
        assert s[k]["Mtheory_tuned_ND_eq_minus_k_N0_gives_zero"] and s[k]["Mtheory_generic_nonzero"]


def test_positive_brane_metric_forbids_periodic_kahler_potential():
    m = _load("a23_monodromy144")
    r = m.A2_positivity()
    assert r["pass_"] and abs(r["doc129_int_Kuu_over_period"] - r["analytic_int"]) < 1e-3


def test_recorded_results_files():
    a23 = json.load(open(os.path.join(_d, "a23_results144.json")))
    assert a23["A2_pass"] and a23["A3_pass"] and a23["A3"]["even_must_pass"]
    assert not a23["A3"]["odd_must_fail_nonvacuous"] and a23["A3"]["supplementary_ok"]   # disclosed
    a4 = json.load(open(os.path.join(_d, "a4_results144.json")))
    assert a4["summary"]["control_pass"] and not a4["summary"]["pinned_found"]
