"""Doc 145 addendum 4: assemble run L5d into results145_level5d.json / log145_level5d.txt by the rules of criteria145_level5_addendum4.json
(commit f6f4c47) and the level-5 outcome. Originator: Shawn Dykes."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from assemble145 import ld, WORK
from assemble5_145 import way2_ok


def rec(tag, mode):
    w = ld(f"L5d_{mode}_{tag}_way2_level5.json")
    if not w: return None
    r = {k: w.get(k) for k in ("ns", "seed", "Npts", "rho", "fit_residual", "fit_cond", "contour_N_vs_2N", "max_rel_coeff_diff_vs_way1", "secs")}
    r.update(way2_ok(w)); r["sector_qr"] = {k: v.get("residual_qr") for k, v in w["sectors"].items()}
    r["verdict_disagreements"] = [k for k, v in w["sectors"].items() if not v.get("empty") and not v["agree_homogeneous_verdict"]]
    return r


def main():
    val = json.load(open(os.path.join(HERE, "results145_level5d_validation.json")))
    a1 = json.load(open(os.path.join(HERE, "results145_level5d_validation_attempt1.json")))
    R = json.load(open(os.path.join(HERE, "results145_level5.json")))
    res = {"originator": "Shawn Dykes", "criteria_commit": "f6f4c47", "validation_X": val, "validation_attempt1": a1,
           "gauge": {m: rec("gauge", m) for m in ("D", "X")}, "main_optional": {m: rec("main", m) for m in ("D", "X")}}
    designated = "X" if val["X_feasible"] else "D"; g = res["gauge"][designated]
    prior_ok = (R["run_L5b"]["main"]["homogeneous"] and R["run_L5b"]["gauge"]["homogeneous"] and R["run_L5b"]["scale"]["homogeneous"]
                and R["run_L5b"]["main"]["way2"]["pass_"] and R["controls"]["K1_random_sources_fail"]["pass_"] and R["controls"]["K4_scaling"]["pass_"]
                and R["irrep_builder_validation_pass"] and R["fit_wellposed"])
    res["designated"] = designated
    if g is None: res["outcome"] = "UNDETERMINED (designated gauge run missing)"
    elif g["pass_"] and g["fit_cond"] <= 1e8 and not g["verdict_disagreements"] and prior_ok: res["outcome"] = "SURVIVES_ORDER_5"
    else: res["outcome"] = "UNDETERMINED"
    res["prior_checks_ok"] = bool(prior_ok)
    json.dump(res, open(os.path.join(HERE, "results145_level5d.json"), "w"), indent=1, default=str)
    L = [f"X feasible: {val['X_feasible']}; designated: {designated}"]
    for grp in ("gauge", "main_optional"):
        for m, r in res[grp].items():
            if r: L.append(f"{grp} {m}: agree {r['max_rel_coeff_diff_vs_way1']:.2e} contour {r['contour_N_vs_2N']:.1e} fit {r['fit_residual']:.1e} cond {r['fit_cond']:.2e} pass={r['pass_']} deviation={r['deviation']} disagree={r['verdict_disagreements']} maxqr={max(r['sector_qr'].values()):.1e} ({r['secs']}s)")
    L.append(f"outcome: {res['outcome']}"); open(os.path.join(HERE, "log145_level5d.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
