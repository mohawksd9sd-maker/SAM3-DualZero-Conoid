"""Doc 145: assemble stage-B work files into results145_stageB.json / log145_stageB.txt and apply the pre-registered
pass rules (criteria145.json, commit 4246b91). Originator: Shawn Dykes."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); WORK = os.environ.get("W145", "/workspace/sam3-3cone-work")


def ld(name):
    p = os.path.join(WORK, name)
    return json.load(open(p)) if os.path.exists(p) else None


def worst(sec, keys=("residual_lstsq", "residual_leftnull")):
    v = [max(s[k] for k in keys) for s in sec.values() if not s.get("empty")]
    return max(v) if v else 0.0


def classify(lv):
    """per-level verdict from way 1"""
    hom = all(s.get("empty") or (s["residual_lstsq"] <= 1e-8 and s["residual_leftnull"] <= 1e-8) for s in lv["sectors"].values())
    obst = [k for k, s in lv["sectors"].items() if not s.get("empty") and s["residual_lstsq"] >= 1e-6 and s["residual_leftnull"] >= 1e-6]
    grey = [k for k, s in lv["sectors"].items() if not s.get("empty") and not (s["residual_lstsq"] <= 1e-8 and s["residual_leftnull"] <= 1e-8) and k not in obst]
    logok = {k: (lv["sectors"][k].get("log_residual_lstsq", 1) <= 1e-8 and lv["sectors"][k].get("log_residual_leftnull", 1) <= 1e-8) for k in obst}
    teeth = min([min(s["random_source_residuals"]) for s in lv["sectors"].values() if not s.get("empty") and s.get("random_source_residuals")] + [1.0])
    return dict(homogeneous=hom, obstructed_sectors=obst, grey_sectors=grey, log_solves=logok, min_random_residual=teeth,
                worst_residual=worst(lv["sectors"]), fit_residual=lv["fit_residual"])


def main():
    res = {"originator": "Shawn Dykes", "criteria_commit": "4246b91"}
    prep = ld("prep.json"); res["first_order"] = prep
    levels = {}
    for tag in ("main", "gauge", "nk", "scale"):
        for n in (2, 3, 4, 5):
            lv = ld(f"{tag}_level{n}.json")
            if lv is None: continue
            rec = classify(lv); rec["rate"] = lv["rate"]
            w2 = ld(f"{tag}_way2_level{n}.json")
            if w2: rec["way2"] = {k: w2.get(k) for k in ("pass_", "max_rel_coeff_diff_vs_way1", "contour_N_vs_2N", "fit_residual", "ns", "seed", "rho", "rho_rule")}
            if w2: rec["way2_sectors"] = w2["sectors"]
            rec["sectors"] = {k: {kk: vv for kk, vv in s.items()} for k, s in lv["sectors"].items()}
            levels[f"{tag}_{n}"] = rec
    res["levels"] = levels
    third = {}
    for tag in ("main", "nk"):
        t = ld(f"{tag}_third_level2.json"); lv = ld(f"{tag}_level2.json")
        if not t: continue
        cmp = {}
        for cas, s in t["sectors_by_casimir"].items():
            j = {"-0.0": "(0, 0)", "0.0": "(0, 0)", "12.0": "(1, 1)", "32.0": "(2, 2)", "60.0": "(3, 3)", "96.0": "(4, 4)"}[cas]
            w1 = lv["sectors"].get(j, {})
            if w1.get("empty") or "source_norm" not in w1: continue
            pred = w1["source_norm"] / s["u_norm"]
            cmp[j] = dict(third_source_norm=s["source_norm"], way1_source_norm_over_u=pred,
                          rel_diff=abs(s["source_norm"] - pred) / max(pred, 1e-300) if pred > 1e-10 else None,
                          third_hom_solvable=bool(s["residual_lstsq"] <= 1e-8 and s["residual_leftnull"] <= 1e-8),
                          way1_hom_solvable=bool(w1["residual_lstsq"] <= 1e-8 and w1["residual_leftnull"] <= 1e-8))
        third[tag] = dict(sectors=cmp, vv_covered=t["vv_norm_covered"],
                          agree=all(c["third_hom_solvable"] == c["way1_hom_solvable"] for c in cmp.values()),
                          max_source_rel_diff=max([c["rel_diff"] for c in cmp.values() if c["rel_diff"] is not None] + [0.0]))
    res["level2_third_route"] = third
    r1 = {}
    for name in ("main_level3.json", "main_level4.json", "main_way2_level3_run1_rho0p015.json", "main_way2_level4.json", "nk_level2.json", "scale_level2.json"):
        p = os.path.join(WORK, "run1", name)
        if os.path.exists(p):
            j = json.load(open(p))
            r1[name] = {k: j.get(k) for k in ("fit_residual", "max_rel_coeff_diff_vs_way1", "contour_N_vs_2N", "rho", "pass_", "homogeneous_solvable")}
            r1[name]["sector_00"] = j["sectors"].get("(0, 0)")
    res["run1_disclosure"] = dict(note="run 1 (stopped): absolute zero-source threshold 1e-11*max(1,|s|) and contour radius 0.25/max|eta_k|; "
                                       "the (0,0) sector, whose source is closed to round-off, was flagged at levels 3-4 and way 2 lost precision at level 4. "
                                       "Run 2 uses |D4 s| <= 1e-9 |D4||s| and sum_k rho^k max|eta_k| = 0.3. All other sectors are unchanged.", files=r1)
    # controls
    K = {}
    mains = [k for k in levels if k.startswith("main_")]
    K["K1_random_sources_fail"] = dict(min_random_residual=min(levels[k]["min_random_residual"] for k in levels), pass_=min(levels[k]["min_random_residual"] for k in levels) >= 1e-4)
    gl = [k for k in levels if k.startswith("gauge_")]
    K["K2_gauge"] = dict(levels=gl, pass_=bool(gl) and all(levels[k]["homogeneous"] for k in gl))
    nk = levels.get("nk_2")
    K["K3_foscolo"] = dict(obstructed_sectors=nk["obstructed_sectors"] if nk else None, residual_11=nk["sectors"]["(1, 1)"]["residual_lstsq"] if nk else None,
                           pass_=bool(nk and nk["obstructed_sectors"] == ["(1, 1)"]))
    sl_ = [k for k in levels if k.startswith("scale_")]
    K["K4_scaling"] = dict(levels=sl_, pass_=bool(sl_) and all(levels[k]["homogeneous"] for k in sl_))
    res["controls"] = K
    fo = prep["main"]; fo_ok = fo["closed_rel"] <= 1e-10 and fo["dThetaprime_rel"] <= 1e-10
    checks_ok = fo_ok and all(K[k]["pass_"] for k in K)
    # main verdict, level by level
    verdict = None; reached = 1; notes = []
    for n in (2, 3, 4, 5):
        k = f"main_{n}"
        if k not in levels: break
        L = levels[k]
        two = L.get("way2", {}).get("pass_", False)
        if L["fit_residual"] > 1e-10 or not two or L["grey_sectors"]:
            verdict = f"UNDETERMINED (level {n}: fit {L['fit_residual']:.1e}, way2 pass {two}, grey {L['grey_sectors']})"; break
        if L["homogeneous"]: reached = n; continue
        if all(L["log_solves"].values()): verdict = f"SURVIVES_WITH_LOG_{n}"; reached = n; break
        verdict = f"OBSTRUCTED_{n}"; break
    if verdict is None: verdict = f"SURVIVES_ORDER_{reached}"
    if not third.get("main", {}).get("agree", False): verdict = "UNDETERMINED (level-2 third route disagrees)"
    res["checks_pass"] = bool(checks_ok)
    res["outcome"] = verdict if checks_ok else f"UNDETERMINED (a required check/control failed; main-mode result alone: {verdict})"
    json.dump(res, open(os.path.join(HERE, "results145_stageB.json"), "w"), indent=1, default=str)
    lines = [f"first order (main): {json.dumps(fo)}"]
    for k, L in levels.items():
        lines.append(f"{k}: rate {L['rate']:.6f} homogeneous={L['homogeneous']} worst={L['worst_residual']:.2e} fit={L['fit_residual']:.1e} "
                     f"obstructed={L['obstructed_sectors']} log={L['log_solves']} min_random={L['min_random_residual']:.2f} way2={L.get('way2')}")
    lines.append(f"level-2 third route: {json.dumps(third)}")
    lines.append(f"controls: {json.dumps(K)}")
    lines.append(f"outcome: {res['outcome']}")
    open(os.path.join(HERE, "log145_stageB.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
