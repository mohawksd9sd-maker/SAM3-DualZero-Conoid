"""Doc 156 tests: remaining sectors of the two-weight test on R^3 x Taub-NUT and the term-by-term Lemma 4.75 boundary terms
(originator: Shawn Dykes)."""
import json, os, sys, math

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc156")
sys.path.insert(0, D)
import far156 as W  # noqa: E402


def test_criteria_and_amendment_preregistered():
    c = json.load(open(os.path.join(D, "criteria156.json")))
    a = json.load(open(os.path.join(D, "amendment156.json")))
    assert c["doc"] == 156 and c["committed_before_any_doc156_code"]
    assert {"S1_structure", "S2_slow_sector", "S3_term_by_term_boundary_terms", "S4_charge_condition"} <= set(c["tests"])
    assert "c1_control_prediction_was_wrong" in a["corrections"]


def test_structure_two_ways():
    r = W.S1()
    assert r["S1_pass"]
    assert abs(r["way1_symbolic"]["norm2_F_closed"] - 4 * math.pi * W.ELL * W.Q) < 1e-9
    assert r["way2_numeric_7D_scalar_reduction"]["control (1+r) f omega_a rel (must be large)"] > 1e-2


def test_slow_sector_rates():
    r = W.S2()
    assert r["S2_pass"]
    assert abs(r["rates"]["mu_face"] + 1) < 0.02 and abs(r["rates"]["nu_generic"] + 3) < 0.05


def test_boundary_flux_matches_saved_and_orientation():
    sig, flux, tv = W.calibrate_sigma(R=8.0)
    assert abs(sig - 1) < 1e-5
    Fm = W.build_forms(W.c_slow)
    sv = json.load(open(os.path.join(D, "results156.json")))["S3"]["candidates"]["slow_c=Q/(4pi)(s^2+1)^-1/2"][0]
    t, rest = W.boundary_integral(lambda p: W.beta_B1(Fm, 0)(p) + W.beta_B1(Fm, 1)(p), 10.0)
    assert abs((t + rest) - sv["B1_total"]) < 1e-6 * abs(sv["B1_total"])


def test_scalar_sector_bounds():
    r = W.S3fast()
    assert r["pass"]


def test_saved_results():
    r = json.load(open(os.path.join(D, "results156.json")))
    assert r["outcome"] == "SLOW_SECTOR_FOUND_CONDITION_NEEDED"
    s = r["S3"]["candidates"]
    sl, fa = s["slow_c=Q/(4pi)(s^2+1)^-1/2_slopes"], s["fast_control_c=Q/(4pi)(s^2+1)^-1_slopes"]
    assert abs(sl["B1_tube"] + 1) < 0.1 and abs(sl["B1_rest"] - 1) < 0.1
    assert abs(fa["B1_tube"] + 3) < 0.2 and abs(fa["B1_rest"]) < 0.1
    assert s["slow_c=Q/(4pi)(s^2+1)^-1/2_stokes_max_rel"] < 1e-3
