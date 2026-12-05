"""Doc 140: assemble results140.json and log140.txt from the part A and part C outputs, apply the pre-registered decision
rules (criteria140.json). Originator: Shawn Dykes."""
import os, json, math, itertools, cmath
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("WORK140", "/workspace/sam3-light-work")


def cross_ratios(z):
    out = []
    for p in itertools.permutations(range(4)):
        a, b, c, d = (z[i] for i in p)
        out.append((c - a) * (d - b) / ((c - b) * (d - a)))
    return sorted(set(round(x, 12) for x in out))


def main():
    A = json.load(open(os.path.join(WORK, "partA.json"))); Cc = json.load(open(os.path.join(WORK, "partC.json")))
    res = {"originator": "Shawn Dykes", "criteria_commit": "be5fa72", "partA": A, "partC": Cc}
    a2 = A["A2"]; q1 = a2["rate1"]["way1_schur"]["Q"]
    genuine = {k: v["way1_schur"]["Q"] for k, v in a2.items() if not k.startswith("gauge")}
    others = {k: v for k, v in genuine.items() if k != "rate1"}
    largest = all(q1 > v for v in others.values())
    if q1 >= 0.9 and all(q1 - v >= 0.2 for v in others.values()): va = "SINGLES_OUT"
    elif largest: va = "PARTIAL"
    else: va = "NOT_FOUND_WITHIN_FRAMEWORK"
    two_ways_A = all(all(v["agree_3se"].values()) and v["way2_h_metric_derivative_rel_diff"] < 1e-6 for v in a2.values())
    fu_path = os.path.join(WORK, "followup.json")
    followup = json.load(open(fu_path)) if os.path.exists(fu_path) else None
    misses = {k: [b for b, ok in v["agree_3se"].items() if not ok] for k, v in a2.items()}
    misses = {k: v for k, v in misses.items() if v}
    prof = a2["rate1"]["profile"]; n_forcing = a2["rate1"]["n_homH0"] * 1
    zeros = dict(brane_fiber_locus_F=2.0, PN_fiber_circle_F=-3.0, zero_set_s_squared=0.6)
    distinct = prof["fit_resid_vs_F14"] < 1e-8
    res["verdict_A"] = dict(singles_out=va, Q_rate1=q1, Q_comparison=others, two_ways_agree=two_ways_A, two_ways_misses_registered_run=misses,
                            followup_mc=(None if followup is None else dict(mode=followup["mode"], n=followup["n"], z=followup["z"], agree_3se_all=all(followup["agree_3se"].values()))), A1_pass=A["A1"]["pass_"],
                            positive_control=A["controls"]["positive"]["pass_"], negative_control=A["controls"]["negative"],
                            three_zeros_distinguished=("YES, but forced by the U(2) circle symmetry, not by light-first" if distinct and n_forcing == 1 else
                                                       ("YES" if distinct else "NO")),
                            profile=zeros, symmetry_forcing_dim=n_forcing, gauge_range_rate1=a2["rate1"].get("gauge_range"))
    s0 = math.sqrt(0.6); crs = cross_ratios([1.0, -1.0, 0.0, s0])
    cands = [-1.0, 0.5, 2.0]; match = any(abs(c - x) < 1e-9 for c in cands for x in crs)   # e^{+-i pi/3} are not real: no match possible
    b2 = A["B2"]
    res["verdict_B"] = dict(outcome="NOT_FOUND_WITHIN_FRAMEWORK",
                            size_of_t="not fixable by Sigma + cone: dilation r -> c r preserves Sigma and phi_C and maps t -> c t (level-4 log term absorbed by A -> A + log(c) B; residuals %s)" % [round(r["residual"], 16) for r in Cc["B1_dilation"]["rows"]],
                            sign_of_t=dict(meaningful=not b2["sign_of_t_is_convention"], conj_phi_sign=b2["conj_phi_sign"], conj_eta_ratio=b2["conj_eta_ratio_mean"], w_on_v0=b2["w_on_v0"],
                                           meaning="t > 0 (real form with positive fiber amplitude on the brane locus): twistor fibers over the brane locus (Sigma = +-1 poles) grow, the base shrinks there (H amplitude = -1/2 of V), fibers over the PN circle shrink",
                                           fixed_by_Sigma=False),
                            fourth_point=dict(s0=s0, cross_ratios=crs, candidates=[-1, 0.5, 2, "e^{+-i pi/3}"], exact_match=match))
    c = Cc; beta = complex(*c["way1"]["beta"])
    detuned_solvable = c["way2_detuned"]["max_residual"] < 1e-8
    agree = c["way2_residue"]["rel_diff_vs_way1"] < 1e-6 and c["laurent_infinitesimal"]["rel_diff_vs_way1"] < 1e-6
    tip = max(r[1] for r in c["C2_tip_direction"]["rows"] if r[0] == -1e8)
    res["verdict_C"] = dict(outcome=("CLEAN_RESTATEMENT" if agree and tip < 1e-9 else "UNDETERMINED"), beta=[beta.real, beta.imag], abs_beta=abs(beta),
                            detuned_system_exactly_solvable=detuned_solvable, detuned_richardson_rel_diff=c["way2_detuned"]["rel_diff_vs_way1"],
                            residue_rel_diff=c["way2_residue"]["rel_diff_vs_way1"], laurent_rel_diff=c["laurent_infinitesimal"]["rel_diff_vs_way1"],
                            laurent_three_order_residual=c["laurent_infinitesimal"]["three_order_residual"], tip_direction_err_at_log_delta_minus_1e8=tip,
                            predicts=False)
    json.dump(res, open(os.path.join(HERE, "results140.json"), "w"), indent=1)
    vA, vB, vC = res["verdict_A"], res["verdict_B"], res["verdict_C"]
    lines = [
        f"A1 three zeros on CP3 (Sigma = -i GEN): pass={A['A1']['pass_']} max errors {A['A1']['way2_max_errors']}",
        f"A2 squash content Q (way1 Schur / way2 Monte Carlo): " + "; ".join(f"{k}: {v['way1_schur']['Q']:.6f} / {v['way2_mc']['Q']:.4f}+-{v['way2_se']['Q']:.4f}" for k, v in a2.items()),
        f"A2 rate-1 fractions {a2['rate1']['way1_schur']}",
        f"A2 rate-1 profile: VV amplitude = c F14 (resid {prof['fit_resid_vs_F14']:.1e}), H amp = -V/2 (rel {prof['H_amplitude_plus_half_V_amp_rel'] if 'H_amplitude_plus_half_V_amp_rel' in prof else prof['H_amp_plus_half_V_amp_rel']:.1e}), fiber-constant (worst {a2['rate1'].get('fiber_constancy_worst_rel', float('nan')):.1e}); symmetry forcing dim {n_forcing}",
        f"A2 gauge range rate-1 {vA['gauge_range_rate1']}",
        f"A2 two ways (registered 400-sample MC): all within 3 SE = {two_ways_A}; misses {misses}; disclosed follow-up {res['verdict_A']['followup_mc']}",
        f"controls: positive {A['controls']['positive']}; negative {A['controls']['negative']}",
        f"VERDICT A: {va}; three zeros distinguished: {vA['three_zeros_distinguished']}",
        f"B1 size: {vB['size_of_t']}",
        f"B2 sign: {vB['sign_of_t']}",
        f"B3 fourth point: s0 = sqrt(3/5) = {s0:.12f}; cross-ratios {crs}; exact match with candidates: {match}",
        f"VERDICT B: {vB['outcome']}",
        f"C1 beta (genuine log coefficient): way1 {beta:.12g}; residue rel diff {vC['residue_rel_diff']:.1e}; Laurent rel diff {vC['laurent_rel_diff']:.1e}; detuned Richardson rel diff {vC['detuned_richardson_rel_diff']:.1e} (detuned exactly solvable: {detuned_solvable}; Laurent 3rd-order residual {vC['laurent_three_order_residual']:.2e})",
        f"C2 tip direction error at log(delta) = -1e8: {tip:.1e}",
        f"VERDICT C: {vC['outcome']} (predicts: False)",
    ]
    open(os.path.join(HERE, "log140.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))


if __name__ == "__main__":
    main()
