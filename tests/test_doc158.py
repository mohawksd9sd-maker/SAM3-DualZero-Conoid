"""Doc 158 tests (originator: Shawn Dykes): docs 131-133 leftover doors."""
import json, math, os, itertools
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc158")
R = json.load(open(os.path.join(_d, "results158.json")))


def test_rules_and_status():
    assert R["P1"] and R["P2"] and R["significant"] is False
    assert all(R["controls"].values()) and all(R["ways_agree"].values())


def test_mixed_periods_truncation_and_metric():
    m = R["M1a"]
    assert m["n_invariant"] == 7 and m["n_mixed"] == 3 and m["max_mixed_gradient"] < 1e-9 and m["max_inner_product_mixed_phi"] < 1e-12 and m["metric_min_eig"] > 0


def test_triangle_rigid_planar_and_stabiliser():
    m = R["M2"]
    assert m["vertex_system_rank"] == 18 and m["triangle_moduli"] == 0 and m["triangle_stabiliser_displaced"] == 1 and m["triangle_stabiliser_undisplaced"] == 6
    assert m["C2_parallel_zero_angles"] == 3


def test_phi_stabilisation_cases():
    m = R["M3"]
    assert m["a_only_ND3"]["RePhi_null_weight"][:2] == [1.0, 1.0] and m["b_all_ND"]["max_abs_Phi_components"] < 1e-9
    assert m["c_runaway"]["A_only (doc 133)"]["n_solutions"] == 0 and m["c_runaway"]["A_plus_untwisted_flux"]["n_solutions"] > 0


def test_theta3_zero_independent():
    # Y(Phi) = sum_m exp(i (Phi + m T)^2 / T) vanishes at Phi = pi/2 + T/2 (theta_3 zero), checked independently
    T = 0.3 + 2.0j; P = math.pi / 2 + T / 2
    Y = sum(np.exp(1j * (P + k * T) ** 2 / T) for k in range(-12, 13))
    assert abs(Y) < 1e-12
    assert abs((P.imag / T.imag) % 1 - 0.5) < 1e-12


def test_matter_vev_points_and_theorem():
    m = R["M4"]
    assert m["kernel"]["only_powers_of_M"] and m["b_theorem"]["max_abs_Phi"] < 1e-9
    c = m["c_image_sum"]
    assert c["position_y_over_L_of_matter_vacua"] == [0.5] and c["n_with_matter_vev"] > 0 and c["M_formula_max_err"] < 1e-9
    assert m["C4"]["single_image_max_Phi"] < 1e-9
