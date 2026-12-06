"""Doc 145 addenda: assemble level 5 (run L5b; run L5a reported as the failed registered run) into results145_level5.json /
log145_level5.txt with the pass rules of criteria145_level5_addendum.json (86b071b) and addendum2 (c262f8c). Originator: Shawn Dykes."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from assemble145 import classify, ld, WORK


def way2_ok(w):
    """registered way-2 rule (addenda 1-3): fit <= 1e-10, contour <= 1e-10, cond <= 1e8, identical verdicts; coefficient agreement <= 1e-9,
    or in (1e-9, 1e-7] = pass reported as a precision deviation"""
    if not w: return dict(pass_=False, deviation=None)
    agree = all(v.get("empty") or v["agree_homogeneous_verdict"] for v in w["sectors"].values())
    d = w["max_rel_coeff_diff_vs_way1"]
    ok = w["fit_residual"] <= 1e-10 and w["contour_N_vs_2N"] <= 1e-10 and w["fit_cond"] <= 1e8 and agree and d <= 1e-7
    return dict(pass_=bool(ok), deviation=bool(ok and d > 1e-9), agree=agree)


def summ(lv, w2=None):
    r = classify(lv); r.update(rate=lv["rate"], ns=lv["ns"], fit_cond=lv["fit_cond"])
    r["sectors"] = lv["sectors"]
    if w2: r["way2"] = {k: w2.get(k) for k in ("pass_", "max_rel_coeff_diff_vs_way1", "contour_N_vs_2N", "fit_residual", "fit_cond", "ns", "seed", "rho", "Npts")}; r["way2"].update(way2_ok(w2)); r["way2_sectors"] = w2["sectors"]
    return r


def main():
    res = {"originator": "Shawn Dykes", "criteria_commits": ["4246b91", "86b071b", "c262f8c"]}
    val = json.load(open(os.path.join(HERE, "results145_level5_validation.json"))); res["irrep_builder_validation_pass"] = val["pass_"]
    a = {}
    for t in ("scale", "gauge", "main"):
        p = os.path.join(WORK, "run_L5a", f"{t}_level5.json")
        if os.path.exists(p):
            lv = json.load(open(p)); c = classify(lv)
            a[t] = dict(ns=lv["ns"], fit_cond=lv["fit_cond"], homogeneous=c["homogeneous"], worst_residual=c["worst_residual"])
    res["run_L5a_registered_60_points"] = dict(runs=a, verdict="UNDETERMINED: K2 gauge control failed (fit rank 1830 < 1860 unknowns)")
    b = {}
    for t in ("main", "gauge"):
        p = os.path.join(WORK, "run_L5b_way2_N64", f"{t}_way2_level5.json")
        if os.path.exists(p):
            w = json.load(open(p)); b[t] = {k: w.get(k) for k in ("max_rel_coeff_diff_vs_way1", "contour_N_vs_2N", "fit_residual", "fit_cond", "Npts")}; b[t].update(way2_ok(w))
            b[t]["sector_qr"] = {k: v.get("residual_qr") for k, v in w["sectors"].items()}
    res["run_L5b_way2_N64"] = dict(runs=b, verdict="UNDETERMINED: gauge-control way 2 missed contour tolerance (1.6e-10) and (5,5) verdict (QR 1.8e-8)")
    L = {t: summ(ld(f"{t}_level5.json"), ld(f"{t}_way2_level5.json")) for t in ("scale", "gauge", "main") if ld(f"{t}_level5.json")}
    res["run_L5b"] = L
    K = {}
    K["K1_random_sources_fail"] = dict(min_random_residual=min(L[t]["min_random_residual"] for t in L), pass_=min(L[t]["min_random_residual"] for t in L) >= 1e-4)
    g = L.get("gauge"); K["K2_gauge"] = dict(homogeneous=g and g["homogeneous"], way2=g and g.get("way2", {}).get("pass_"), pass_=bool(g and g["homogeneous"] and g.get("way2", {}).get("pass_")))
    s = L.get("scale"); K["K4_scaling"] = dict(pass_=bool(s and s["homogeneous"]))
    res["controls"] = K
    m = L["main"]; w = m.get("way2", {})
    wellposed = all(x is not None and x <= 1e8 for x in (m["fit_cond"], w.get("fit_cond"), g["fit_cond"], g.get("way2", {}).get("fit_cond")))
    if not (val["pass_"] and wellposed and all(K[k]["pass_"] for k in K)): verdict = "UNDETERMINED (check/control failed)"
    elif m["fit_residual"] > 1e-10 or not w.get("pass_") or m["grey_sectors"]: verdict = "UNDETERMINED (main: fit/way2/grey)"
    elif m["homogeneous"]: verdict = "SURVIVES_ORDER_5"
    elif all(m["log_solves"].values()): verdict = "SURVIVES_WITH_LOG_5"
    else: verdict = "OBSTRUCTED_5"
    res["fit_wellposed"] = wellposed; res["outcome"] = verdict
    json.dump(res, open(os.path.join(HERE, "results145_level5.json"), "w"), indent=1, default=str)
    lines = [f"irrep builder validation (j=1..6): {val['pass_']}", f"run L5a (60 points): {json.dumps(a)}", f"run L5b way 2 with N=64/128: {json.dumps(b)}"]
    for t, r in L.items():
        lines.append(f"L5b {t}: rate {r['rate']:.6f} ns {r['ns']} cond {r['fit_cond']:.2e} fit {r['fit_residual']:.1e} homogeneous={r['homogeneous']} worst={r['worst_residual']:.2e} "
                     f"obstructed={r['obstructed_sectors']} min_random={r['min_random_residual']:.2f} way2={r.get('way2')}")
        for k, sc in r["sectors"].items():
            if not sc.get("empty"): lines.append(f"   {k}: res {sc['residual_lstsq']:.2e}/{sc['residual_leftnull']:.2e} rhs_rel {sc['rhs_rel']:.2e} closed={sc['source_closed']} ker {sc['kernel_dim']} coker {sc['cokernel_dim']}"
                                                + (f" | way2 qr {r['way2_sectors'][k]['residual_qr']:.2e}" if r.get("way2_sectors") and k in r["way2_sectors"] and "residual_qr" in r["way2_sectors"][k] else ""))
    lines += [f"controls: {json.dumps(K)}", f"fit well-posed: {wellposed}", f"outcome: {verdict}"]
    open(os.path.join(HERE, "log145_level5.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))


if __name__ == "__main__":
    main()
