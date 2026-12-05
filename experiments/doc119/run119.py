"""Doc 119 driver: runs parts A-E, evaluates the pre-registered criteria (criteria119.json, committed before any computation)
and writes results119.json and log119.txt."""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lift119, reduce119, pde119, asym119
def main():
    t0 = time.time(); crit = json.load(open(os.path.join(HERE, "criteria119.json")))
    L = lift119.run(); R = reduce119.run(); P = pde119.run(); A = asym119.run()
    F, C = L["F3"], L["CP3"]
    def comp_ok(link, n):
        cs = link["fixed_components"]
        return (link["n_fixed_components_found"] == n and len(cs) == n and all(c["abs_weights"] == [0.0, 0.0, 1.0, 1.0, 1.0, 1.0] for c in cs)
                and all(abs(c["exponent_range"][0] + 1) < 0.02 and abs(c["exponent_range"][1] + 1) < 0.02 for c in cs)
                and link["residual_symmetry_dim"] == 3 and link["ric_minus_5g"] < 1e-10 and link["metric_plus_B_over_12"] < 1e-10)
    i0, i1 = F["Rc_maps_vertex0_to"], F["Rc_maps_vertex1_to"]
    cyc = i0 != 0 and i1 != 1 and i0 != i1                                 # fixed-point-free permutation of 3 objects = 3-cycle
    ev = dict(
        C1_tuned_lift=bool(comp_ok(F, 3) and cyc),
        C2_pair_lift=bool(comp_ok(C, 2)),
        C3_chiral_count=bool(R["chiral_count"] == dict(tuned=9, displaced=9) and R["toy_displaced_c"]["triple_points"] == 0 and R["toy_tuned"]["triple_points"] == 3),
        C4_reducible_to_3D=bool(R["cohomogeneity"]["displaced_one_brane"]["cohomogeneity"] <= 3),
        C5_numerics=bool(min(P["observed_orders"]) >= 1.5 and max(r["residual_rel"] for r in P["rows"]) <= 1e-8 and F["K2_closed_form_maxdev"] <= 1e-10 and C["K2_closed_form_maxdev"] <= 1e-10))
    go = all(ev.values())
    verdict = dict(criteria=ev, cloud_3D_run="GO" if go else "NO-GO",
                   reason=("all pre-registered criteria met" if go else "failed: " + ", ".join(k for k, v in ev.items() if not v)),
                   shape_plausible=bool(ev["C1_tuned_lift"] and ev["C2_pair_lift"] and ev["C3_chiral_count"]),
                   displaced_PDE_dimension=R["cohomogeneity"]["displaced_one_brane"]["cohomogeneity"],
                   slowest_displacement_rate=A["slowest_decaying_displacement_rate"], any_rate_minus1=A["any_mode_at_rate_minus1"], significant=False)
    out = dict(criteria_file=crit, lift=L, reduce=R, pde=P, asym=dict(displacement_sector_rows=A["displacement_sector_rows"],
               slowest=A["slowest_decaying_displacement_rate"], any_rate_minus1=A["any_mode_at_rate_minus1"], rows=A["rows"]), verdict=verdict,
               runtime_s=round(time.time() - t0, 1))
    json.dump(out, open(os.path.join(HERE, "results119.json"), "w"), indent=1, default=str)
    lines = ["== doc 119: free 2D test of the three-brane collision lift (pre-registered criteria in criteria119.json) ==", "",
             "-- A. tuned triple point = C(SU(3)/T^2) / U(1)_AW (exact, doc 118 engine) --",
             f"metric = -B/12: dev {F['metric_plus_B_over_12']:.1e};  Ric - 5g: {F['ric_minus_5g']:.1e};  exp(2 pi X) = w3*1 (central): dev {F['exp_2piX_is_central_w3']:.1e}",
             f"|K|^2 = p1p2+p2p3+p3p1 on the orbit triangle (p = |row 3|^2): max dev {F['K2_closed_form_maxdev']:.1e};  fixed components found: {F['n_fixed_components_found']} (triangle vertices)"]
    for c in F["fixed_components"]:
        lines.append(f"   vertex {c['vertex']}: |K| {c['K_norm']:.1e}, |weights| {c['abs_weights']}, signed (rel. J) {c['signed_weights_J']}, d log h / d log r_perp in [{c['exponent_range'][0]:.6f}, {c['exponent_range'][1]:.6f}]")
    lines += [f"residual symmetry dim {F['residual_symmetry_dim']} (SO(3));  R_c: vertex 0 -> {F['Rc_maps_vertex0_to']}, 1 -> {F['Rc_maps_vertex1_to']} (Z3 cycles the three D6 loci)", "",
              "-- B. pairwise point = C(CP^3) / U(1) --",
              f"metric = -B/12: dev {C['metric_plus_B_over_12']:.1e};  Ric - 5g: {C['ric_minus_5g']:.1e};  X in sp(2): {C['X_in_sp2']:.1e};  |K|^2 = 2t(1-t) - s^2: max dev {C['K2_closed_form_maxdev']:.1e}",
              f"fixed components found: {C['n_fixed_components_found']};  residual symmetry dim {C['residual_symmetry_dim']}"]
    for c in C["fixed_components"]:
        lines.append(f"   component: |weights| {c['abs_weights']}, signed {c['signed_weights_J']}, exponent [{c['exponent_range'][0]:.6f}, {c['exponent_range'][1]:.6f}]")
    lines += ["", "-- C. symmetry reduction: dimension of the circle-invariant PDE --", f"SL checks: {R['SL_checks']}"]
    for k, v in R["cohomogeneity"].items(): lines.append(f"   {k:28s}: stabiliser {v['stabiliser_dim']}, generic orbit {v['generic_orbit_dim']}, cohomogeneity {v['cohomogeneity']}")
    lines += [f"   random non-concurrent triples (20): max stabiliser {R['random_nonconcurrent_max_stabiliser']}",
              f"pairwise Kahler angles / pi (symmetric triple): {R['kahler_angles']['symmetric']}",
              f"pairwise Kahler angles / pi (doc 118 toy triple, chi1 = 1): {R['kahler_angles']['toy']}",
              f"hexagonal Z3 toy: {R['hex_toy']}",
              f"toy (doc 118 stacks): tuned {R['toy_tuned']}, c displaced {R['toy_displaced_c']} -> chirals {R['chiral_count']}",
              "grid costs (35 fields, float64, x10 solver work vectors):"] + [f"   {g}" for g in R["grid_costs"]]
    lines += ["", "-- D. 2D reduced problem (tuned, SO(3)-invariant; weak-coupling IIA harmonic function) --",
              f"reduced operator on the disc: {P['coefficients']}  (ellipticity det {P['ellipticity_det']});  exact superposition residual {P['exact_solution_residual']:.1e}"]
    for r in P["rows"]: lines.append(f"   N={r['N']:4d}  h={r['h']:.5f}  unknowns={r['unknowns']:7d}  rel residual {r['residual_rel']:.1e}  max error {r['max_error']:.3e}  trunc {r['max_trunc']:.3e}  ({r['solve_s']} s)")
    lines.append(f"   observed orders: {[round(o, 3) for o in P['observed_orders']]}")
    lines += ["", "-- E. displacement sector at infinity (charge 0, spin 1) --"] + [f"   {r}" for r in A["displacement_sector_rows"]]
    lines += [f"slowest decaying non-gauge displacement-sector rate: {A['slowest_decaying_displacement_rate']};  any mode at rate -1: {A['any_mode_at_rate_minus1']}", "",
              f"== verdict: {json.dumps(verdict, default=str)}", f"runtime {out['runtime_s']} s"]
    open(os.path.join(HERE, "log119.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
if __name__ == "__main__": main()
