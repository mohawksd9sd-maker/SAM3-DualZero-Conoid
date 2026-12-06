"""Doc 162 tests (originator: Shawn Dykes): p+q = 12 sectors of C(CP3), completeness hypothesis H and the order-13
resonance predicted by doc 146. Reads the recorded results; criteria commit 0b52ab6."""
import json, os

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc162")
R = json.load(open(os.path.join(_d, "results162.json")))
C = json.load(open(os.path.join(_d, "criteria162.json")))


def test_registration():
    assert R["originator"] == C["originator"] == "Shawn Dykes" and R["criteria_commit"] == "0b52ab6"


def test_controls_and_consistency():
    assert R["controls_ok"] and R["consistency_ok"] and R["teeth_ok"] and R["ways_agree"] and not R["grey_any"]


def test_root_formula_all_sectors():
    for k, s in R["sectors"].items():
        assert s["built"] and s["formula_match"], k
    assert R["formula_deviations"] == [] and R["extra"] == []


def test_predicted_integer_roots_present():
    s48, s66 = R["sectors"]["(4, 8)"], R["sectors"]["(6, 6)"]
    assert s48["positive_integer_roots"] == [13] and s66["positive_integer_roots"] == [12]
    assert s48["reached_type"] and s48["gauge_way2"]["13.0"]["genuine"] >= 1


def test_outcome_follows_registered_rules():
    e = R["sectors"]["(4, 8)"]["excess_way1"]["13"]
    expect = "CONFIRMED" if e == 1 else ("MISSED" if e == 0 else "NO_REGISTERED_OUTCOME_APPLIES")
    assert R["outcome"] == expect


def test_H_every_sector():
    assert R["H_all"] and all(s["H"] == "H_HOLDS" for s in R["sectors"].values())
