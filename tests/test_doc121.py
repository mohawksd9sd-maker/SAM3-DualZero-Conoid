"""Doc 121: ALC (finite-circle) analytic count for the displaced three-brane lift."""
import json, os, sys
import numpy as np
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc121"))
import count121
@pytest.fixture(scope="module")
def R():
    return count121.run()
def test_criteria_preregistered():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc121", "criteria121.json")))
    assert c["fixed_before_computation"] and set(c["outcomes"]) == {"POSITIVE_CONDITIONAL", "NEGATIVE", "INCONCLUSIVE"}
    assert c["predictions"] == {"excess_U1": 1, "excess_SO2U1": 1, "finite_circle_rate_IIA_heuristic": 2}
def test_IIA_local_model():
    A = count121.part_A()
    assert all(abs(p[0] - 1) < 1e-12 and abs(p[1]) < 1e-12 for p in A["SL_phase_Omega_on_oriented_planes"])
    assert all(np.allclose(v, [1 / 3] * 3) for v in A["pairwise_principal_angles_over_pi"].values())
    assert A["global_translation_rank"] == 6 and A["relative_displacement_dim"] == 3
    assert np.allclose(A["displacement_casimir_eigenvalues"], 2) and A["displacement_is_a_k_equal"]
    assert np.allclose(A["Z3_on_displacement"], np.eye(3))
    for v in A["displaced_points"].values():
        assert v["equilateral"] and v["points_lie_in_a_tensor_C"] and v["triple_point_residual"] > 0.1
    assert (A["SO2_invariant_brane_translations"], A["SO2_invariant_global_translations"], A["SO2_invariant_relative_displacement"]) == (3, 2, 1)
def test_ALC_asymptotic_spectrum():
    B = count121.part_B()
    assert [B["harmonic_poly_dims"][m]["dim"] for m in range(5)] == [1, 3, 5, 7, 9]
    assert [B["harmonic_poly_dims"][m]["SO2_dim"] for m in range(5)] == [1, 1, 1, 1, 1]
    assert (B["window_U1"], B["window_SO2U1"]) == (9, 3)
    assert abs(B["decay_rate_fit"]["translation"] + 2) < 0.01 and abs(B["decay_rate_fit"]["rotation"] + 1) < 0.01
def test_cone_spectra(R):
    C = R["C"]
    assert C["CP3"]["good"] and not C["F3"]["good"]
    f, c = C["F3"]["lowest_positive_sym"], C["CP3"]["lowest_positive_sym"]
    assert abs(f["mu"] - 18) < 1e-6 and abs(c["mu"] - 16.753049) < 1e-5
    assert C["F3"]["has_mu30_sym"] and C["CP3"]["has_mu30_sym"]
def test_count_and_verdict(R):
    D, V = R["D"], R["verdict"]
    assert D["required"] == {"U1": 8, "SO2U1": 2} and D["min_excess"] == {"U1": 1, "SO2U1": 1}
    assert V["outcome"] == "POSITIVE_CONDITIONAL" and V["strict_doc120_reading"].startswith("INCONCLUSIVE") and V["significant"] is False
    assert R["cost"]["label"].startswith("CONDITIONAL") and R["cost"]["total_usd"][0] < R["cost"]["total_usd"][1]
