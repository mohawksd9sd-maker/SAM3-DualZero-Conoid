"""Doc 138b tests (originator: Shawn Dykes): duality search for T0 <-> T1 and the dedicated vacuum census."""
import importlib.util, json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc138b")
sys.path.insert(0, _d)


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(_d, name + ".py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod


d = _load("duality138b")


def test_basis_and_exact_volume_match_doc131():
    r = d.U0()
    assert r["pass_"] and r["untwisted_b3"] == 7 and r["vol_vs_doc131_hitchin_max_err"] < 1e-10


def test_continuous_automorphisms_two_ways_and_T0_not_mixed():
    r = d.U1_continuous(npts=40, npts_supp=160)
    sup = r["runs"]["supplementary_160"]
    assert r["pass_"] and sup["dim_fd"] == sup["dim_exact"] == 10 and r["algebra_equals_centraliser"]
    assert sup["max_T0_T1_mixing"] < 1e-8 and sup["max_T0_moved_into_other_directions"] < 1e-8


def test_exact_recheck_accepts_tori23_swap_and_rejects_T0_T1_swap():
    r3 = np.random.default_rng(3); rpts = [d.rand_rational(r3) for _ in range(3)]
    sw23 = d.mat_of([0, 1, 3, 2, 6, 5, 4], [1, 1, 1, 1, 1, 1, 1])
    ok23, _ = d.exact_ratio_const(sw23, rpts)
    sw01 = d.mat_of([1, 0, 2, 3, 4, 5, 6], [1] * 7)
    ok01, _ = d.exact_ratio_const(sw01, rpts)
    assert ok23 is True and ok01 is False


def test_direction_degree_separates_T0_and_T1_two_ways():
    r = d.U_degree()
    assert r["two_ways_agree"] and r["deg_T0"] == 12 and r["deg_T1"] == 3


def test_recorded_duality_results():
    res = json.load(open(os.path.join(_d, "duality138b.json")))
    assert res["outcome"] == "NOT_FOUND_WITHIN_TESTED_FRAMEWORKS"
    assert res["U1_discrete"]["n_confirmed_exact"] == res["U1_discrete"]["n_screen_survivors"] == res["U1_discrete"]["n_confirmed_numeric20"]
    assert res["U1_discrete"]["n_T0_to_T1"] == 0 and res["U1_normaliser"]["n_T0_to_T1"] == 0
    assert res["control_normaliser_maps_in_survivors"]["pass_"]


def test_census_control_refinds_doc138_AdS_point():
    c = _load("census138b")
    r = c.control()
    assert r["refound"] and r["max_dev"] < 1e-6


def test_recorded_census_consistent():
    res = json.load(open(os.path.join(_d, "census138b.json")))
    assert res["control"]["refound"]
    a = res["analysis"]
    assert res["n_verified_mp"] == res["n_found_np"] == a["n_vacua"]
    if a["n_vacua"] < 20:
        assert res["outcome"] == "UNDERPOWERED"
