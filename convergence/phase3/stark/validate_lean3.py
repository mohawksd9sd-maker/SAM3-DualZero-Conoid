"""STARK: validate build_lean3 against the full released build (S.irrep + FL.homH_kron) on general (a,b,c) sectors:
Hom multiplicities, singular values of M(lam) at 6 rates, and the full seed rate_check output (kernel/jump/excess/H_ii)."""
import json, time, sys
from common3 import *
lam1 = (-7 + np.sqrt(97)) / 2
labs = [(0,0,0),(2,0,0),(2,2,0),(2,2,2),(4,2,0),(4,2,2),(4,4,2),(6,2,2),(6,4,2),(4,4,4),(6,4,4),(8,4,2),(6,6,2)]
out = dict(sectors={})
for lab in labs:
    t = time.time(); full = build(lab); tf = time.time() - t
    t = time.time(); ln = build_lean3(lab); tl = time.time() - t
    rec = dict(dim=full["dim"], low_dim=ln["low_dim"], homs_full=[len(full["b"][k]) for k in range(6)], homs_lean=[len(ln["b"][k]) for k in range(6)],
               inv_err=ln["inv_err"], orth_err=ln["orth_err"], secs_full=round(tf, 2), secs_lean=round(tl, 2))
    if rec["homs_full"] == rec["homs_lean"] and rec["homs_full"][2] + rec["homs_full"][3] > 0:
        Mf = L.pencil(full)[3]; Ml = L.pencil(ln)[3]; diff = 0.0
        for lam in (0.7, lam1, 2 * lam1, 3.3, 5 * lam1, 6 * lam1):
            sf = np.linalg.svd(Mf(lam), compute_uv=False); sl = np.linalg.svd(Ml(lam), compute_uv=False)
            diff = max(diff, float(np.abs(sf - sl).max() / sf.max()))
        rec["max_rel_singular_value_diff"] = diff
        lams = [j * lam1 for j in range(1, 7)]
        rf = rate_check(full, lams); rl = rate_check(ln, lams)
        strip = lambda r: {k: (v["kernel"], v["jump"], v["excess"], v["H_ii"], v["grey"]) for k, v in r["rates"].items()}
        rec["seed_rate_check_identical"] = (strip(rf) == strip(rl)) and rf["generic_kernel"] == rl["generic_kernel"] and rf["generic_rankY"] == rl["generic_rankY"]
    out["sectors"][str(lab)] = rec; print(lab, rec, flush=True)
out["pass"] = all(r["homs_full"] == r["homs_lean"] and r.get("max_rel_singular_value_diff", 0) < 1e-10 and r.get("seed_rate_check_identical", True) for r in out["sectors"].values())
json.dump(out, open(os.path.join(HERE, "..", "..", "results", "validate_lean3.json"), "w"), indent=1); print("pass", out["pass"])
