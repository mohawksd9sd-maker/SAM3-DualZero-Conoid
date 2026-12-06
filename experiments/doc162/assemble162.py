"""Doc 162 assembly (originator: Shawn Dykes): applies the pre-registered criteria (criteria162.json, commit 0b52ab6)
to the per-sector test outputs, adds the 'teeth' check e(12.37) = e(13.37) = 0 (way 1), and writes results162.json."""
import os, sys, json, math, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sectors162 as S
AL = S.AL; WORK = S.WORK
ALL = [(0, 12), (2, 10), (4, 8), (6, 6), (8, 4), (10, 2), (12, 0)]
PRED = {(4, 8): 13, (6, 6): 12}


def kern(op, lam):
    D3, D4, Tp, M = AL.pencil(op); r, g = AL.svals_rank(M(lam)); return M(lam).shape[1] - r, bool(g)


def teeth(op):
    out = {}
    for l in (12.37, 13.37):
        k1, g1 = kern(op, l); k2, g2 = kern(op, l + 0.37); out[str(l)] = dict(excess=k1 - k2, grey=g1 or g2)
    return out


def main():
    res = dict(doc="162", originator="Shawn Dykes", criteria_commit="0b52ab6", sectors={}, controls={})
    for (p, q), tag in (((0, 2), "_control"), ((0, 4), "_control"), ((0, 10), "_control"), ((2, 8), "_control")):
        t = json.load(open(os.path.join(WORK, f"test_{p}_{q}{tag}.json")))
        res["controls"][str((p, q))] = dict(excess1={k: v[0] for k, v in t["way1"]["excess"].items()}, excess2=t["way2"]["excess"],
                                            posint=t["way1"]["positive_integer_roots"], formula_match=t["way1"]["formula_match"],
                                            gauge=t["way2"]["gauge"], kernels2={k: v["kernel"] for k, v in t["way2"]["kernel"].items()})
    c = res["controls"]
    ctrl_ok = (c["(0, 2)"]["excess1"]["1"] == 1 and c["(0, 2)"]["excess2"]["1.0"] == 1 and c["(0, 4)"]["excess1"]["4"] == 1
               and c["(0, 4)"]["excess2"]["4.0"] == 1 and not c["(0, 10)"]["posint"] and not c["(2, 8)"]["posint"])
    built_all = True; ways_agree = True; grey_any = False; consist_ok = True; teeth_ok = True; extra = []; deviations = []
    for p, q in ALL:
        fj = os.path.join(WORK, f"test_{p}_{q}.json"); fp = os.path.join(WORK, f"irr_{p}_{q}.pkl")
        if not (os.path.exists(fj) and os.path.exists(fp)):
            res["sectors"][str((p, q))] = dict(built=False); built_all = False; continue
        t = json.load(open(fj)); rec = pickle.load(open(fp, "rb")); w1, w2 = t["way1"], t["way2"]
        op = S.load_ops(p, q); th = teeth(op)
        e1 = {k: v[0] for k, v in w1["excess"].items()}; e2 = w2["excess"]
        agree = e1["12"] == e2["12.0"] and e1["13"] == e2["13.0"]; ways_agree &= agree
        grey = bool(w1["grey"] or w2["grey"] or any(v[1] for v in w1["excess"].values()) or any(v["grey"] for v in th.values()))
        grey_any |= grey
        cons = dict(cas=abs(rec["cas"] - rec["cas_formula"]) < 1e-8, dd=rec["dd"] < 1e-10, orth=rec["orth"] < 1e-10,
                    T_proj=w1["T_proj_residual"] < 1e-10, bracket=max(rec["bracket_check"]) < 1e-10)
        consist_ok &= all(cons.values()); teeth_ok &= all(v["excess"] == 0 for v in th.values())
        H = "H_HOLDS" if (w1["H_i"] and w1["H_ii"] and w1["N2_residual"] < 1e-9 and not w1["grey"]) else "H_NOT_VERIFIED"
        for r in w1["positive_integer_roots"]:
            if r <= 60 and PRED.get((p, q)) != r: extra.append([str((p, q)), r])
        if not w1["formula_match"]: deviations.append(dict(sector=str((p, q)), eigs=w1["eigs"], pred=w1["predicted_roots"]))
        m = {k: w1["rates"][k].get("m") for k in ("12", "13")}
        res["sectors"][str((p, q))] = dict(built=True, dim=rec["dim"], cas=rec["cas"], cas_formula=rec["cas_formula"], swap=rec["swap"],
                                          reached_type=bool(rec["swap"][1] >= 1), homs=rec.get("homs"), sv_gap=rec.get("sv_gap"),
                                          consistency=cons, roots=w1["eigs"], predicted_roots=w1["predicted_roots"], formula_match=w1["formula_match"],
                                          positive_integer_roots=w1["positive_integer_roots"], excess_way1=e1, excess_way2=e2, ways_agree=agree,
                                          gauge_way2=w2["gauge"], m=m, teeth=th, grey=grey, H=H, D1_mp_vs_exact=w2["D1_mp_vs_exact"])
    s48 = res["sectors"].get("(4, 8)", {})
    if not s48.get("built") or not ways_agree or grey_any or not ctrl_ok or not consist_ok or not teeth_ok:
        outcome = "UNDETERMINED"
    else:
        e = s48["excess_way1"]["13"]; root13 = 13 in s48["positive_integer_roots"]
        gen = s48["gauge_way2"].get("13.0", {}).get("genuine", 0)
        if e == 1 and root13 and gen >= 1:
            outcome = "CONFIRMED" if s48["reached_type"] else "CONFIRMED_ROOT_SECTOR_UNREACHED"
        elif e == 0:
            outcome = "MISSED"
        else:
            outcome = "NO_REGISTERED_OUTCOME_APPLIES"   # e(13) is neither 1 nor 0; the registered list has no label for this
    res.update(outcome=outcome, controls_ok=ctrl_ok, all_built=built_all, ways_agree=ways_agree, grey_any=grey_any,
               consistency_ok=consist_ok, teeth_ok=teeth_ok, extra=extra, formula_deviations=deviations,
               H_all=all(v.get("H") == "H_HOLDS" for v in res["sectors"].values() if v.get("built")))
    json.dump(res, open(os.path.join(HERE, "results162.json"), "w"), indent=1, default=str)
    S.checkpoint(f"doc162 assembled: outcome={outcome} controls_ok={ctrl_ok} all_built={built_all} ways_agree={ways_agree} grey={grey_any} "
                 f"teeth_ok={teeth_ok} consistency_ok={consist_ok} extra={extra} deviations={len(deviations)} H_all={res['H_all']}")
    return res


if __name__ == "__main__":
    main()
