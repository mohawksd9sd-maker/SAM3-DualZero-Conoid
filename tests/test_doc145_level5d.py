"""Doc 145 addendum 4 (run L5d). Checks the recorded results against criteria145_level5_addendum4.json
(commit f6f4c47). Originator: Shawn Dykes."""
import json, os
HERE = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc145")
R = json.load(open(os.path.join(HERE, "results145_level5d.json")))
C = json.load(open(os.path.join(HERE, "criteria145_level5_addendum4.json")))


def test_attempt1_validation_kept_and_designated_is_X():
    a1 = R["validation_attempt1"]
    assert a1["X_feasible"] is False and a1["rule_i_cauchy"] is False          # test compared X at N=16 with D at N=32
    assert R["validation_X"]["X_feasible"] is True and R["validation_X"]["rule_i_cauchy"] is True
    assert R["designated"] == "X" and C["rerun"]["designated_run"].startswith("X if feasible")


def test_designated_gauge_X_passes_unchanged_tolerances():
    g = R["gauge"]["X"]
    assert g["ns"] == 250 and g["seed"] == 3
    assert g["fit_residual"] <= 1e-10 and g["fit_cond"] <= 1e8
    assert g["contour_N_vs_2N"] <= 1e-10 and g["max_rel_coeff_diff_vs_way1"] <= 1e-9
    assert g["pass_"] and not g["verdict_disagreements"] and not g["deviation"]


def test_gauge_D_miss_is_kept_and_does_not_override():
    d = R["gauge"]["D"]
    assert d["contour_N_vs_2N"] > 1e-10 and not d["pass_"]                    # 1.8e-10 vs 1e-10
    assert d["max_rel_coeff_diff_vs_way1"] <= 1e-9 and not d["verdict_disagreements"]
    # D is reported; the verdict uses only the designated run (X)


def test_optional_main_passed_both_variants():
    for m in ("D", "X"):
        r = R["main_optional"][m]
        assert r["pass_"] and r["max_rel_coeff_diff_vs_way1"] <= 1e-9 and r["contour_N_vs_2N"] <= 1e-10


def test_outcome_is_survives_order_5():
    assert R["prior_checks_ok"] and R["outcome"] == "SURVIVES_ORDER_5"
