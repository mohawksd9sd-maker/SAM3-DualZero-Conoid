"""SAM-3 (originator: Shawn Dykes). Check: lean (a,a,0) builder vs the full released build: Hom multiplicities and singular values of
M(lam) (basis independent) at several rates."""
import json, time
from lean import *
out = dict(originator="Shawn Dykes", sectors={})
lam1 = (-7 + np.sqrt(97)) / 2
for a in (0, 2, 4, 6, 8, 10, 12):
    t = time.time(); full = build((a, a, 0)); tf = time.time() - t
    t = time.time(); ln = build_lean(a); tl = time.time() - t
    rec = dict(homs_full=[len(full["b"][k]) for k in range(6)], homs_lean=[len(ln["b"][k]) for k in range(6)], inv_err=ln["inv_err"], secs_full=tf, secs_lean=tl)
    if rec["homs_full"] == rec["homs_lean"] and rec["homs_full"][2] + rec["homs_full"][3] > 0:
        Mf = L.pencil(full)[3]; Ml = L.pencil(ln)[3]; diff = 0.0
        for lam in (0.7, lam1, 2 * lam1, 3.3, 17 * lam1, 36 * lam1):
            sf = np.linalg.svd(Mf(lam), compute_uv=False); sl = np.linalg.svd(Ml(lam), compute_uv=False)
            diff = max(diff, float(np.abs(sf - sl).max() / sf.max()))
        rec["max_rel_singular_value_diff"] = diff
    out["sectors"][str(a)] = rec; print(a, rec, flush=True)
out["pass"] = all(r["homs_full"] == r["homs_lean"] and r.get("max_rel_singular_value_diff", 0) < 1e-10 for r in out["sectors"].values())
json.dump(out, open("../numerics/validate_lean.json", "w"), indent=1); print("pass", out["pass"])
