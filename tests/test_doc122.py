"""Doc 122: order-eps adiabatic correction for the displaced three-brane ALC configuration."""
import json, math, os, sys
import numpy as np
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc122"))
import corr122
@pytest.fixture(scope="module")
def R():
    return corr122.run()
def test_criteria_preregistered():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc122", "criteria122.json")))
    assert c["fixed_before_computation"] and set(c["outcomes"]) == {"SURVIVES_CONDITIONAL", "FAILS", "INCONCLUSIVE"}
    assert abs(c["predictions"]["pair_source_magnitude_dV_ImOmega"] - 3 * math.sqrt(3) / 8) < 1e-6
def test_leading_order_monopole(R):
    q = R["Q1"]
    assert q["relative_monopole_residual"] < 1e-6 and q["dF"] < 1e-5 and q["prim"] < 1e-12 and q["other_sign_residual"] > 1
def test_controls(R):
    c = R["controls"]
    assert abs(c["I_SU2_angles"]) < 1e-9 and abs(c["I_parallel"]) < 1e-9
    assert abs(c["I_hexagonal_pair"] - 3 * math.sqrt(3) / 8) < 1e-8
def test_sources_and_bending(R):
    d, u = R["displaced"], R["undisplaced"]
    assert all(abs(abs(v) - 3 * math.sqrt(3) / 8) < 1e-8 for v in d["I"].values())
    assert all(abs(v) < 1e-9 for v in u["net_I"].values())
    assert d["source_closed_form_rel_err"] < 1e-10 and d["laplacian_rel_err"] < 1e-4
    for b in d["bending"].values():
        assert b["max_bending_displacement"] < 2 * 0.5 * (3 * math.sqrt(3) / 8) / math.sqrt(3) + 1e-9
        assert abs(b["fit_exponent"] + 1) < 0.01 and abs(b["dist_ratio_check"] - math.sqrt(3) / 2) < 1e-12
def test_verdict(R):
    v = R["verdict"]
    assert v["Q1"] and v["Q2"] and v["Q3"] and v["outcome"] == "SURVIVES_CONDITIONAL" and v["significant"] is False
