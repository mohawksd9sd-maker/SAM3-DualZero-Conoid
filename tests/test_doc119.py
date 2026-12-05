"""Doc 119 tests: free 2D test of the three-brane collision lift and the go/no-go for the 3D cloud run."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc119")
subprocess.run([sys.executable, os.path.join(D, "run119.py")], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results119.json")))
def test_criteria_were_preregistered_and_unchanged():
    c = json.load(open(os.path.join(D, "criteria119.json")))
    assert set(c["GO_requires_all"]) == {"C1_tuned_lift", "C2_pair_lift", "C3_chiral_count", "C4_reducible_to_3D", "C5_numerics"}
    assert R["criteria_file"] == c
def test_flag_cone_quotient_is_three_charge_one_D6():
    F = R["lift"]["F3"]
    assert F["metric_plus_B_over_12"] < 1e-12 and F["ric_minus_5g"] < 1e-12 and F["K2_closed_form_maxdev"] < 1e-12
    assert F["n_fixed_components_found"] == 3 and F["residual_symmetry_dim"] == 3
    for c in F["fixed_components"]:
        assert c["abs_weights"] == [0.0, 0.0, 1.0, 1.0, 1.0, 1.0] and abs(c["exponent_range"][0] + 1) < 1e-4 and abs(c["exponent_range"][1] + 1) < 1e-4
    assert {F["Rc_maps_vertex0_to"], F["Rc_maps_vertex1_to"]} == {2, 0}
def test_cp3_cone_quotient_is_two_charge_one_D6():
    C = R["lift"]["CP3"]
    assert C["n_fixed_components_found"] == 2 and C["residual_symmetry_dim"] == 3 and C["K2_closed_form_maxdev"] < 1e-12
    assert all(c["abs_weights"] == [0.0, 0.0, 1.0, 1.0, 1.0, 1.0] for c in C["fixed_components"])
def test_reduction_dimensions():
    co = R["reduce"]["cohomogeneity"]
    assert co["tuned_symmetric_triple"]["cohomogeneity"] == 2
    assert co["displaced_one_brane"]["cohomogeneity"] == 5 and co["displaced_along_axis"]["cohomogeneity"] == 5
    assert co["generic_nonconcurrent"]["cohomogeneity"] == 6 and R["reduce"]["random_nonconcurrent_max_stabiliser"] == 0
def test_toys_and_chiral_count():
    r = R["reduce"]; assert r["chiral_count"] == {"tuned": 9, "displaced": 9}
    h = r["hex_toy"]; assert h["I"] == [3, 3, -3] and h["tuned"]["triple_points"] == 3 and h["displaced"]["distinct_points"] == 9
    assert h["cohomogeneity_tuned"]["cohomogeneity"] == 2 and all(abs(x - 1 / 3) < 1e-3 for p in h["kahler_angles"] for x in p)
    assert r["cohomogeneity"]["toy_tuned_triple"]["cohomogeneity"] == 5          # doc 118 toy triple points are not the symmetric triple
def test_2d_solver_second_order():
    P = R["pde"]; assert P["exact_solution_residual"] < 1e-10
    assert [r["N"] for r in P["rows"]] == [128, 256, 512] and all(r["residual_rel"] < 1e-10 for r in P["rows"])
    assert all(1.8 < o < 2.3 for o in P["observed_orders"]) and P["rows"][-1]["max_error"] < 3e-5
def test_displacement_asymptotics_and_verdict():
    assert R["asym"]["slowest"] == [-7.0, "(1,1)"] and R["asym"]["any_rate_minus1"] is False
    v = R["verdict"]; assert v["cloud_3D_run"] == "NO-GO" and v["criteria"]["C4_reducible_to_3D"] is False
    assert all(v["criteria"][k] for k in ("C1_tuned_lift", "C2_pair_lift", "C3_chiral_count", "C5_numerics")) and not v["significant"]
