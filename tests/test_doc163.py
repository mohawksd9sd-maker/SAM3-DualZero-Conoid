"""Doc 163 tests (originator: Shawn Dykes): (A) advance test of the excess rule, (B) explicit-group symmetry detector,
(C) real vs complex dimension. Reads recorded results; criteria commit 6b98502."""
import json, os

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc163")
R = json.load(open(os.path.join(_d, "results163.json")))
C = json.load(open(os.path.join(_d, "criteria163.json")))
OLD28 = {(p, q) for p in range(0, 13, 2) for q in range(0, 13, 2) if p + q <= 12}


def test_registration():
    assert R["originator"] == C["originator"] == "Shawn Dykes" and R["criteria_commit"] == "6b98502"


def test_partA_only_new_sectors_and_label_logic():
    a = R["partA"]
    for k in a["per_sector"]:
        p, q = map(int, k.strip("()").split(","))
        assert (p, q) not in OLD28 and p + q >= 14
    labs = [s["status"] for s in a["per_sector"].values()]
    exp = "UNDETERMINED" if not (a["controls_ok"] and a["consistency_ok"]) else ("FAIL" if "FAIL" in labs else "GREY" if "GREY" in labs else "PASS")
    assert a["outcome"] == exp


def test_partA_rule_values():
    for k, s in R["partA"]["per_sector"].items():
        sat = s["homs"] == [1, 6, 15, 20, 15, 6]
        if s["status"] == "PASS":
            assert all(e == (3 if sat else 1) for e in s["e"]) and s["e"] == s["e2"]


def test_partB_controls_validated_first():
    b = R["partB"]
    assert b["planted_pass"] and b["planted"]["ctrl2_generic_no_symmetry"] == "NO_SYMMETRY" and b["planted"]["ctrl1_symmetric_SO3"] == "MULTIPLET_3"


def test_partC_controls():
    assert R["partC"]["(0, 2)"]["outcome"] == "ALL_1_REAL" and R["partC"]["(4, 2)"]["outcome"] == "ALL_3_REAL"

def test_partB_main_sectors():
    b = R["partB"]
    assert b["outcome_main"] == {"(4, 8)": "NO_SYMMETRY", "(6, 6)": "NO_SYMMETRY"}
    assert b["planted"]["ctrl3_Z3_only"] == "SPLIT"


def test_partC_main_sectors():
    for k in ("(4, 8)", "(6, 6)"):
        assert R["partC"][k]["outcome"] == "ALL_3_REAL" and R["partC"][k]["real_dim"] == [3, 3]


def test_partA_predicted_integer_roots():
    a = R["partA"]
    assert a["outcome"] == "PASS" and a["n_sectors_tested"] == 10
    assert 24.0 in a["per_sector"]["(0, 18)"]["roots"] and a["per_sector"]["(0, 18)"]["e"] == [1, 1]
    assert 17.0 in a["per_sector"]["(2, 12)"]["roots"] and a["per_sector"]["(2, 12)"]["e"] == [1, 1]
