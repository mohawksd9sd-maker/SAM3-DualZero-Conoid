"""Doc 91 checks: figure-eight / absolute-zero layer (vision: Shawn Dykes)."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = json.load(open(os.path.join(ROOT, "experiments", "doc91", "results_fig91.json")))


def test_lemniscate_is_inverted_mass_shell():
    assert F["A_inversion_identity_ratio"] in ("-1", "1")
    assert all(v == "0" for v in F["A_checks"].values())
    assert F["A_node"]["r_limit"] == "0" and F["A_node"]["slope_limit"] == "1" and F["A_node"]["r_at_finite_eta_positive"]


def test_c_invariance_and_dual_zero_ladder():
    assert F["A_boost_invariance"]["max_residual"] < 1e-10
    assert [round(s, 9) for s in F["A_boost_invariance"]["null_tangent_slopes_after_boost"]] == [1.0, -1.0]
    assert F["B_identity_max_dev"] < 1e-12
    assert all((q["eta"] > 0) == (q["n"] % 2 == 0) for q in F["B_ladder"])


def test_algebraic_geometry():
    assert len(F["C_lemniscate_singular_points"]) == 3 and all(p["hessian_det"] != "0" for p in F["C_lemniscate_singular_points"])
    assert F["C_genus"] == {"arithmetic": 3, "lemniscate_geometric": 0, "cassini_geometric": 1}


def test_figure_eight_knot_and_tree():
    d = F["D_figure_eight"]
    assert d["determinant"] == 5 and d["signature"] == 0 and not d["tricolourable"]
    assert abs(d["hyperbolic_volume"] - 2.0298832128193) < 1e-10
    assert abs(d["monodromy_eigenvalues"][1] - d["phi_squared"]) < 1e-12
    assert F["E_tree"]["sphere_sizes"] == F["E_tree"]["formula"]


def test_no_numerology_signal_and_koide_split():
    assert F["F_numerology"]["p_value"] > 0.05
    k = F["G_koide"]
    assert abs(k["pull"]) < 2 and abs(k["Q_up_MZ"] - 2 / 3) > 0.05 and abs(k["Q_down_MZ"] - 2 / 3) > 0.05
