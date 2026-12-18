"""STARK extension (beyond the box's j=1..6 seed run): rates j*lam1, j = 1..8, in the NEW sectors reached at levels 7 and 8 from the
(2,2,0) Z3-orbit seed (labels even, each <= 2j, sum <= 4j, sorted a>=b>=c), using the validated lean builder. Same criteria as
s3s3_pencil_check.py seed. One JSON per sector (resumable)."""
import json, time, sys
from common3 import *
lam1 = (-7 + np.sqrt(97)) / 2
def reach(J):
    s = set()
    for j in range(1, J + 1):
        for a in range(0, 2 * j + 1, 2):
            for b in range(0, a + 1, 2):
                for c in range(0, b + 1, 2):
                    if a + b + c <= 4 * j: s.add((a, b, c))
    return s
labs = sorted(reach(8) - reach(6), key=lambda t: (sum(t), t))
outp = os.path.join(HERE, "..", "..", "results", "seed_ext_j7_8"); os.makedirs(outp, exist_ok=True)
print("sectors", len(labs), flush=True)
for lab in labs:
    fn = os.path.join(outp, "sector_%d_%d_%d.json" % lab)
    if os.path.exists(fn): continue
    t = time.time(); n_exact = RT.homs(*lab)
    if all(x == 0 for x in n_exact[:6]):
        json.dump(dict(homs_exact=n_exact[:6], note="no equivariant forms", all_as_predicted=True), open(fn, "w")); continue
    op = build_lean3(lab); n_num = [len(op["b"][k]) for k in range(6)]
    r = rate_check(op, [j * lam1 for j in range(1, 9)])
    r.update(homs_numeric=n_num, homs_exact=n_exact[:6], homs_match=bool(n_num == n_exact[:6]), dim=op["dim"], low_dim=op["low_dim"], inv_err=op["inv_err"])
    ok = True
    for key, v in r["rates"].items():
        p = predicted(lab, v["lam"], n_exact); v["predicted_excess"] = p
        if p is not None and (v["excess"] != p or v["jump"] != p): ok = False
        if not v["H_ii"] or v["grey"]: ok = False
    r["all_as_predicted"] = ok and r["homs_match"]; r["secs"] = round(time.time() - t, 1)
    json.dump(r, open(fn, "w"), indent=1)
    nz = {k: (v["excess"], v["jump"]) for k, v in r["rates"].items() if v["excess"] or v["jump"]}
    print(time.strftime("%H:%M:%S"), lab, "low", op["low_dim"], "homs", n_num, "match", r["homs_match"], "inv %.1e" % op["inv_err"], "nonzero", nz, "ok", r["all_as_predicted"], "(%.1fs)" % r["secs"], flush=True)
print("done")
