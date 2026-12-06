"""Doc 158: docs 131-133 leftover doors (mixed/twisted periods, membrane-instanton rigidity, Phi1/Phi2 stabilisation,
matter vevs via the triangle Yukawa). Originator: Shawn Dykes. Free, local, about 8 minutes, 2 BLAS threads."""
import json, os, sys, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import part_geom as G
import part_sugra as S


def run():
    t0 = time.time()
    j1, grp = G.J.J1()
    m1a = G.M1a(grp, np.random.default_rng(156))
    comp = [G.fixed_T3_count(g) for g in grp if np.isclose(np.trace(g), -1)]
    grid = [G.fixed_components_grid(g) for g in grp if np.isclose(np.trace(g), -1)]
    m1b = dict(fixed_T3_components_per_reflection_way1=comp, way2_grid=grid, agree=comp == grid, total_components=sum(comp),
               S3_conjugacy_classes_of_loci_sketch=2, twisted_3forms_per_locus=3,
               note="the 3 reflections are conjugate under the order-3 rotation, which maps components of one to components of another; 6 components fall into 2 classes of size 3 [sketch, not enumerated]. Kahler potential for the twisted periods beyond the orbifold point needs the resolution (not built): PARKED")
    m2 = G.M2(grp); m2["triangle_stabiliser_displaced"] = G.triangle_stabiliser(grp); m2["triangle_stabiliser_undisplaced"] = G.triangle_stabiliser(grp, (0, 0, 0))
    m2["flat_T3_candidates"] = G.M2c()
    m3 = S.M3(np.random.default_rng(1562))
    m4 = S.M4(np.random.default_rng(1561))
    m4["d_sugra"] = S.M4d(np.random.default_rng(1563))
    c = m4["c_image_sum"]
    ctrl = dict(
        C1=bool(m1a["C1_slice_vol_err"] < 1e-12),
        C2=bool(m2["C2_parallel_zero_angles"] == 3 and all(v == 0 for v in m2["zero_angles"].values())),
        C3=bool(m3["control_no_ND"]["RePhi_null_weight"] == [1.0, 1.0, 1.0]),
        C4=bool(m4["C4"]["single_image_max_Phi"] < 1e-9 and m4["C4"]["prefactor_nonzero_Phi"] == [round(m4["C4"]["prefactor_expected"], 6)]))
    ways = dict(
        M1a=bool(m1a["max_mixed_gradient"] < 1e-9 and m1a["max_inner_product_mixed_phi"] < 1e-12 and m1a["n_mixed"] == 3),
        M1b=bool(m1b["agree"]),
        M2=bool(m2["vertex_system_rank"] == 18 and all(v == 0 for v in m2["zero_angles"].values())),
        M3=bool(m3["b_all_ND"]["max_abs_Phi_components"] < 1e-9 and m3["a_only_ND3"]["RePhi_null_weight"][:2] == [1.0, 1.0]),
        M4a=bool(m4["kernel"]["only_powers_of_M"] and m4["kernel"]["kernel_dim"] == 1),
        M4b=bool(m4["b_theorem"]["max_abs_Phi"] < 1e-9),
        M4c=bool(c["zero_match"] < 1e-9 and c["position_y_over_L_of_matter_vacua"] == [0.5] and (c["M_formula_max_err"] or 1) < 1e-9))
    verdict = dict(
        M1a="CONSISTENT_TRUNCATION" if ways["M1a"] else "CHECK",
        M1b="COUNTED; beyond-orbifold Kahler PARKED",
        M2="PLANAR_TRIANGLE_RIGID; b1(S3)=0; McLean zero-mode count PARKED",
        M3_a="RePhi1, RePhi2 flat (null) with only ND3; Phi3 fixed at 0",
        M3_b="all three Phi_i fixed at 0 when ND_i != 0",
        M3_c="runaway removed by adding the untwisted flux (A_only: 0 solutions; A + flux: 1 distinct vacuum, Phi_i flat since ND = 0)",
        M4b="Phi = 0 on every branch where Phi enters only through X = Y(Phi) M",
        M4c="FOUND_WITHIN_TOY (global SUSY, image-sum Yukawa): matter-vev SUSY points at the theta_3 zero, y = L/2 (x = -1)",
        M4d="NOT_FOUND in the doc 131 supergravity toy at x = -1 (Phi = 0 only); one q != 0 point at Phi = 0 appears with untwisted flux, origin not analysed")
    res = dict(doc="158", originator="Shawn Dykes", J1=j1, M1a=m1a, M1b=m1b, M2=m2, M3=m3, M4=m4, controls=ctrl, ways_agree=ways,
               P1=all(ctrl.values()), P2=all(ways.values()), verdict=verdict, significant=False, runtime_s=time.time() - t0)
    json.dump(res, open(os.path.join(HERE, "results158.json"), "w"), indent=1, default=str)
    L = ["doc 158 results (originator: Shawn Dykes)",
         f"M1a mixed forms {m1a['n_mixed']}, max d logVol {m1a['max_mixed_gradient']:.1e}, Hitchin <psi,phi> {m1a['max_inner_product_mixed_phi']:.1e}, min Hessian eig of -3 log Vol {m1a['metric_min_eig']:.4f}, mixed-flipping symmetry in Aut found {m1a['symmetry_found']} (96 normaliser elements checked)",
         f"M1b components {comp} / grid {grid}; 2 classes x 3 twisted forms (sketch); beyond-orbifold Kahler parked",
         f"M2 angles {m2['kahler_angles_deg']}, zero angles {m2['zero_angles']}, vertex system rank {m2['vertex_system_rank']}/18, triangle moduli {m2['triangle_moduli']}, angle sums {m2['per_torus_angle_sum_deg']}, stabiliser displaced {m2['triangle_stabiliser_displaced']} undisplaced {m2['triangle_stabiliser_undisplaced']}, flat calibrated T3 candidates {m2['flat_T3_candidates']['flat_associative_T3_found']} (b1 = 3, not rigid)",
         f"M3 a(ND3 only): null dims {m3['a_only_ND3']['null_dims']}, Re Phi null weights {m3['a_only_ND3']['RePhi_null_weight']}; b(all ND): max|Phi| {m3['b_all_ND']['max_abs_Phi_components']:.1e}, Re Phi null weights {m3['b_all_ND']['RePhi_null_weight']}; control {m3['control_no_ND']['RePhi_null_weight']}; runaway {m3['c_runaway']}",
         f"M4a invariant monomials {m4['kernel']['invariant_monomials_deg_le_9']}; M4b {m4['b_theorem']}",
         f"M4c theta zero predicted {c['theta_zero_predicted']} numeric {c['theta_zero_numeric']}; {c['n_solutions']} solves: {c['n_Phi0_M0']} at Phi=M=0, {c['n_with_matter_vev']} with M != 0 at y/L {c['position_y_over_L_of_matter_vacua']} (x = {c['x_at_matter_vacua']}); M formula err {c['M_formula_max_err']}",
         f"M4d {m4['d_sugra']}", f"C4 {m4['C4']}", f"controls {ctrl}; ways {ways}", f"verdict {verdict}"]
    open(os.path.join(HERE, "log158.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    run()
