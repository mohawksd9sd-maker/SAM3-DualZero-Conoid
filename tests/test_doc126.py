"""Doc 126 tests: what fixes the +1 knob |a|/eps? (originator: Shawn Dykes)"""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc126"))
import knob126 as K  # noqa: E402


def test_criteria():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc126", "criteria126.json")))
    assert c["doc"] == 126 and "two_ways" in c["rules"] and "negative_wording" in c["rules"]


def test_triangle_area_and_calibration():
    for d in ([1, 0, 0], [0.3, -0.4, 0.866]):
        d = np.array(d, float) / np.linalg.norm(d)
        t = K.triangle(1.7 * d)
        assert abs(t["area"] / 1.7**2 - 3 * math.sqrt(3)) < 1e-9
        assert abs(abs(t["omega_integral"]) - t["area"]) < 1e-9 and t["complex_line_rank"] == 2


def test_torsion_and_charge_flat():
    assert K.K1()["pass_"] and K.K3()["pass_"]


def test_flux_pins_endpoint_only():
    r = K.K5()
    assert r["pass_"] and r["V_min_at_a"] == 0.0


def test_full_run():
    r = K.run()
    assert r["K0"]["pass_"] and r["K2"]["pass_"] and r["outcome"] == "ENDPOINT_ONLY"
    assert not r["interior_value_found"] and not r["significant"]
