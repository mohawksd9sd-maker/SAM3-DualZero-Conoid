"""Doc 142 tests (originator: Shawn Dykes): the rate-1 squashing mode is not in the Sp(2)-invariant (cohomogeneity-one)
sector; its largest symmetric ansatz is U(2), cohomogeneity three; the Sp(2) ODE controls reproduce Bryant-Salamon."""
import importlib.util, os, sys

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc142")
sys.path.insert(0, _d)


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(_d, name + ".py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def test_mode_not_in_invariant_sector_largest_ansatz_u2():
    r = _load("sector142").main()
    assert r["verdict_S"] == "NOT_IN_INVARIANT_SECTOR"
    assert r["S1_way1"]["stab_dim"] == 4 == r["S2_way2_5x5"]["stab_dim_so5"]
    assert r["S1_way1"]["positive_control_trivial_stab_dim"] == 10 and r["S1_way1"]["must_fail_random_stab_dim"] == 0
    assert r["S2_cohomogeneity"]["cohomogeneity_cone"] == 3
    assert not r["S1_way2b_trivial_sector"]["mu20_present"]


def test_sp2_ode_controls():
    m = _load("ode142")
    d = m.derive()
    assert d["match_literature"] and max(abs(c) for c in d["consistency"]) < 1e-12
    runs, ic = m.bs_runs()
    assert all(r["max_rel_err_vs_closed_form"] < 1e-9 for r in runs.values())
    assert max(m.torsion_along(runs["DOP853"]["sol"], [1.0])) < 1e-6
