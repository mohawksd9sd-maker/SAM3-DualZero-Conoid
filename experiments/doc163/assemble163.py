"""Doc 163 assembly (originator: Shawn Dykes): registered labels from resultsA163.json and resultsBC163.json (criteria 6b98502)."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, "resultsA163.json"))); BC = json.load(open(os.path.join(HERE, "resultsBC163.json")))
NEW = ["(14, 0)", "(16, 0)", "(18, 0)", "(0, 14)", "(0, 16)", "(0, 18)", "(12, 2)", "(14, 2)", "(10, 4)", "(2, 12)"]
ctrlA = all(v["status"] == "PASS" for v in A["controls"].values())
tested = {k: A["sectors"][k] for k in NEW if k in A["sectors"] and A["sectors"][k]["status"] not in ("NOT_BUILT", "NO_INVARIANT")}
not_tested = [k for k in NEW if k not in tested]
roots = [r for s in tested.values() for r in s["roots"]]
cons_ok = all(all(s["consistency"].values()) and s["eig_ok"] and all(r["teeth"] for r in s["roots"]) for s in tested.values())
labs = [r["label"] for r in roots]
if not (ctrlA and cons_ok): overall = "UNDETERMINED"
elif "FAIL" in labs: overall = "FAIL"
elif "GREY" in labs: overall = "GREY"
else: overall = "PASS"
partA = dict(outcome=overall, controls_ok=ctrlA, consistency_ok=cons_ok, n_sectors_tested=len(tested), n_roots_tested=len(roots), not_tested=not_tested,
             r1_all=all(s["r1_ok"] for s in tested.values()),
             full_fibre_roots=sum(1 for r in roots if r["predicted"] == 3), integer_roots=[(k, r["root"], r["excess1"]) for k, s in tested.items() for r in s["roots"] if abs(r["root"] - round(r["root"])) < 1e-9],
             per_sector={k: dict(status=s["status"], homs=s["homs"], e=[r["excess1"] for r in s["roots"]], e2=[r["excess2"] for r in s["roots"]], roots=[r["root"] for r in s["roots"]], dim=s["dim"]) for k, s in tested.items()},
             full_size_integer_root_beyond_12="(14,4) root 17: NOT_FEASIBLE (registered in advance; memory)")
pl = BC["planted"]; secs = BC.get("sectors", {})
partB = dict(planted_pass=pl["pass"], planted={k: v["outcome"] for k, v in pl.items() if k != "pass"},
             sectors={k: dict(outcome=v["partB"]["outcome"], n_passing=v["partB"]["n_passing"],
                              n_residuals=[(e["res0"], e["res1"]) for e in v["partB"]["elements"] if e["name"] == "n"],
                              min_nonidentity_residual=min(max(e["res0"], e["res1"]) for e in v["partB"]["elements"] if e["name"] != "c0")) for k, v in secs.items()},
             geometry=BC["geometry"])
partB["outcome_main"] = ({k: partB["sectors"][k]["outcome"] for k in ("(4, 8)", "(6, 6)") if k in partB["sectors"]} if pl["pass"] else "UNDETERMINED")
partC = {k: dict(outcome=v["partC"]["outcome"], real_dim=[v["partC"]["real_dim_way1"], v["partC"]["real_dim_way2"]], genuine=v["genuine_dim"]) for k, v in secs.items()}
summ = dict(originator="Shawn Dykes", criteria_commit="6b98502", partA=partA, partB=partB, partC=partC)
json.dump(summ, open(os.path.join(HERE, "results163.json"), "w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str)[:4000])
