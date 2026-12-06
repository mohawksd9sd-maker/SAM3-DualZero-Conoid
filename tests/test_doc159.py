"""Doc 159 tests (originator: Shawn Dykes): matter at the mirror-fixed branch of the Z_n quotient quivers."""
import json, os
import numpy as np

R = json.load(open(os.path.join(os.path.dirname(__file__), "..", "experiments", "doc159", "results159.json")))


def test_rules_and_verdicts():
    assert R["P1"] and R["P2"] and R["significant"] is False
    assert R["verdict"] == {"Q1": "MATTER_AT_JUNCTION_ONLY", "Q2": "MIRROR_IS_SYMMETRY", "Q3": "NONE_REMAINING"}


def test_branch_counts_all_n():
    for r in R["Q1"]:
        n = r["n"]
        assert r["way1"]["mass_rank"] == 2 * n * n and r["way1"]["orbit_rank"] == n * n and r["way1"]["massless_chiral_multiplets"] == 0
        assert r["way2_recombined_index"] == 0 and r["junction"]["index_per_pair"] == [1, 1, 1] and r["junction"]["anomalies"] == [0, 0, 0]


def test_lambda_zero_control():
    for i, c in enumerate(R["C2"]):
        assert c["mass_rank"] == 0 and c["massless"] == 2 * (i + 1) ** 2


def test_recombination_index_independent():
    I = np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    assert I[0, 1] + I[0, 2] == 0           # D1 vs D2+D3
    assert I[1, 0] + I[1, 2] == 0 and I[2, 0] + I[2, 1] == 0   # every node: the ring is anomaly-free
    P = np.eye(3)[[0, 2, 1]]
    assert np.array_equal(P @ I @ P.T, -I)


def test_mirror_symmetry_numbers():
    q = R["Q2"]
    assert q["PIP_equals_minus_I"] and q["W_antiholomorphic_max_err"] < 1e-12 and q["fixes_X23_branch"] and q["swaps_X12_X31_branches"]
