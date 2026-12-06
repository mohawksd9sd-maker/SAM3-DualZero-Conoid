"""Doc 162 addendum 1 tests (originator: Shawn Dykes, POST_HOC): why the excess is 3. Reads recorded results; criteria commit ff723c3."""
import json, os

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc162", "addendum1")
R = json.load(open(os.path.join(_d, "results162a1.json"))); S = R["summary"]
V162 = json.load(open(os.path.join(_d, "..", "results162.json")))


def test_registration_and_verdict_untouched():
    assert S["originator"] == "Shawn Dykes" and S["criteria_commit"] == "ff723c3" and S["status"] == "POST_HOC" and S["doc162_verdict_unchanged"]
    assert V162["outcome"] == "NO_REGISTERED_OUTCOME_APPLIES"      # doc 162's verdict is not relabelled


def test_artifact_ruled_out_and_semisimple_triple():
    assert all(v == "RULED_OUT" for v in S["E1"].values())
    assert S["E6"]["(4, 8)"] == ["SEMISIMPLE_TRIPLE"] * 2 and S["E6"]["(6, 6)"] == ["SEMISIMPLE_TRIPLE"] * 2
    assert S["planted_controls"]["E6_ok"]


def test_E2_detector_failed_its_planted_control():
    assert not S["planted_controls"]["E2_B_ok"] and S["E2"] == "UNDETERMINED_CONTROL_FAILED"   # no symmetry claim is made


def test_hom_block_ruled_out_and_jump_source():
    assert S["E3"]["(4, 8)"] == "RULED_OUT" and S["E3"]["(6, 6)"] == "RULED_OUT"
    assert S["E5"]["(4, 8)"] == "INTERSECTION_ONLY" and S["E5"]["(6, 6)"] == "INTERSECTION_ONLY"


def test_excess_rule_over_all_sectors():
    e = S["E4"]
    assert e["rule_holds_in_all_rows"] and not e["grey_any"] and e["registered_label"] == "SECTOR_SPECIFIC" and not e["matches_registered_UNIFORM_3"]
    for t in e["table"]:
        assert t["excess"] == t["excess_way2"]
        assert (all(v == 3 for v in t["excess"]) if t["saturated"] else all(v in (0, 1) for v in t["excess"]))
    assert e["n_saturated_roots"] == 20


def test_source_projection_counts():
    e7 = S["E7"]
    assert e7["S_inv"] == {"(4, 8)": 3, "(6, 6)": 3} and e7["S_even"] == {"(4, 8)": 3, "(6, 6)": 0} and e7["theorem_injective_all"]
