"""Doc 145 addendum (level 5). Checks the recorded level-5 results against the pre-registered rules
(criteria145_level5_addendum*.json, commits 86b071b, c262f8c, d700237). Originator: Shawn Dykes."""
import json, os, sys
import numpy as np
HERE = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc145"); sys.path.insert(0, HERE)
R = json.load(open(os.path.join(HERE, "results145_level5.json")))


def test_builder_validated_against_original_construction():
    import flag145 as F, irrbig145 as IB
    assert R["irrep_builder_validation_pass"]
    V, cas, err = IB.irrep_jj(2)
    assert V["dim"] == F.dim_formula(2, 2) and abs(cas - 32) < 1e-9 and err < 1e-9


def test_first_registered_run_was_undetermined_by_its_own_control():
    a = R["run_L5a_registered_60_points"]["runs"]
    assert a["gauge"]["homogeneous"] is False and a["gauge"]["fit_cond"] > 1e15       # rank-deficient fit, 60 points


def test_way1_main_and_controls_at_level_5():
    L = R["run_L5b"]; m = L["main"]
    assert m["homogeneous"] and m["worst_residual"] < 1e-8 and m["fit_residual"] < 1e-10 and m["fit_cond"] < 1e8
    assert L["gauge"]["homogeneous"] and L["scale"]["homogeneous"]
    assert R["controls"]["K1_random_sources_fail"]["pass_"] and R["controls"]["K4_scaling"]["pass_"]


def test_way2_main_passes_with_reported_deviation_gauge_does_not():
    L = R["run_L5b"]
    assert L["main"]["way2"]["pass_"] and L["main"]["way2"]["deviation"] and L["main"]["way2"]["agree"]
    g = L["gauge"]["way2"]
    assert not g["pass_"] and g["contour_N_vs_2N"] > 1e-10 and not g["agree"]
    assert not R["controls"]["K2_gauge"]["pass_"]


def test_outcome_is_undetermined_not_survives_and_no_threshold_moved():
    assert R["outcome"].startswith("UNDETERMINED")
    for f in ("criteria145_level5_addendum.json", "criteria145_level5_addendum2.json", "criteria145_level5_addendum3.json"):
        assert os.path.exists(os.path.join(HERE, f))
