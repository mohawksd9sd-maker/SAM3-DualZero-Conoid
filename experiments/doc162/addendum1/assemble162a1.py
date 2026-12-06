"""Doc 162 addendum 1 assembly (originator: Shawn Dykes): registered outcomes per candidate from results162a1.json (criteria ff723c3). POST-HOC."""
import os, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); fn = os.path.join(HERE, "results162a1.json"); r = json.load(open(fn))
S = r["sectors"]; pc = r["planted_controls"]
homs = {}
for row in r["E4_rows"]:
    p, q = row["pq"]
    for w in ("/workspace/sam3-13-work", "/workspace/sam3-137e-work"):
        f = f"{w}/irr_{p}_{q}.pkl"
        if os.path.exists(f):
            rec = pickle.load(open(f, "rb")); homs[(p, q)] = [len(rec["b"][k]) for k in range(6)]; break
SAT = [1, 6, 15, 20, 15, 6]
tab = []; rule_ok = True; grey = False
for row in r["E4_rows"]:
    p, q = row["pq"]
    e1 = [x["excess1"] for x in row["roots"]]; e2 = [x["excess2"] for x in row["roots"]]
    grey |= any(x["grey1"] or x["grey2"] for x in row["roots"])
    sat = homs[(p, q)] == SAT
    rule_ok &= (e1 == e2) and (all(v == 3 for v in e1) if sat else all(v in (0, 1) for v in e1))
    tab.append(dict(pq=[p, q], homs=homs[(p, q)], saturated=sat, gauge_rank=row["gauge_rank"], excess=e1, excess_way2=e2))
sat_rows = [t for t in tab if t["saturated"]]; non_rows = [t for t in tab if not t["saturated"]]
ctrl_E6 = all(pc[k]["E6"]["outcome"] == o for k, o in (("A", "SEMISIMPLE_TRIPLE"), ("B", "SEMISIMPLE_TRIPLE"), ("C", "JORDAN_LINKED")))
ctrl_E2_B_ok = pc["B"]["E2"]["outcome"] == "NONE"
big = ["(4, 8)", "(6, 6)"]
summary = dict(
    originator="Shawn Dykes", criteria_commit="ff723c3", status="POST_HOC", doc162_verdict_unchanged=True,
    planted_controls=dict(A_E2=pc["A"]["E2"]["outcome"], B_E2=pc["B"]["E2"]["outcome"], C_E2=pc["C"]["E2"]["outcome"], E6=[pc[k]["E6"]["outcome"] for k in "ABC"],
                          E6_ok=ctrl_E6, E2_B_ok=ctrl_E2_B_ok),
    E1={k: S[k]["E1"]["outcome"] for k in S},
    E2=("UNDETERMINED_CONTROL_FAILED" if not ctrl_E2_B_ok else {k: S[k]["E2"]["outcome"] for k in S}),
    E2_raw={k: dict(outcome=S[k]["E2"]["outcome"], algebra_dim=S[k]["E2"]["algebra_dim"], commutant_dim=S[k]["E2"]["commutant_dim"]) for k in S},
    E3={k: S[k]["E3"]["outcome"] for k in S},
    E4=dict(rule_found="excess is 3 at BOTH formula roots of every sector whose Hom dims are the full fibre dims [1,6,15,20,15,6], and 0 or 1 in every other sector",
            matches_registered_UNIFORM_3=False, registered_label="SECTOR_SPECIFIC", rule_holds_in_all_rows=bool(rule_ok), grey_any=bool(grey),
            n_sectors=len(tab), saturated_sectors=[t["pq"] for t in sat_rows], n_saturated_roots=2 * len(sat_rows),
            non_saturated_excess_values=sorted({v for t in non_rows for v in t["excess"]}), table=tab),
    E5={k: S[k]["E5"]["outcome"] for k in S},
    E6={k: [S[k]["E6"]["way1"]["outcome"], S[k]["E6"]["way2"]["outcome"]] for k in S},
    E7=dict(sectors={k: S[k]["E7_way1"] for k in big}, way2_theorem_control=r["E7_way2"],
            S_inv={k: S[k]["E7_way1"]["S_inv"] for k in big}, S_even={k: S[k]["E7_way1"]["S_even"] for k in big},
            theorem_injective_all=all(v.get("injective", False) for v in r["E7_way2"].values() if "ranks" in v)),
    teeth_kernel_at_shift_equals_gauge={k: S[k]["teeth_kernel_at_shift"] == S[k]["gauge_rank"] for k in S},
)
r["summary"] = summary; json.dump(r, open(fn, "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in summary.items() if k not in ("E4",)}, indent=1, default=str)[:3500]); print({k: v for k, v in summary["E4"].items() if k != "table"})
