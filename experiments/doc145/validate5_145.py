"""Doc 145 addendum: validate irrbig145 against the doc-145 construction for (j,j), j = 1..6 (pre-registered). Originator: Shawn Dykes."""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import flag145 as F, stageA145 as SA, irrbig145 as IB
out = {}; ok = True
for j in range(1, 7):
    t0 = time.time()
    V1, _, cas1 = F.irrep(j, j); a1 = SA.analyse(V1)
    V2, cas2, cerr = IB.irrep_jj(j)
    b2 = {k: F.homH(V2, k) for k in range(6)}; d2 = {k: IB.dmat_lean(V2, k, b2[k], b2[k + 1]) for k in range(5)}
    a2 = SA.analyse(V2, b2, d2)
    mu1, mu2 = np.array(a1["mu"]), np.array(a2["mu"]); l1, l2 = np.array(a1["lap0"]), np.array(a2["lap0"])
    rec = dict(dim=[V1["dim"], V2["dim"]], cas=[cas1, cas2, 4 * j * j + 8 * j], cas_scalar_err=cerr, homT=[a1["homT_dims"], a2["homT_dims"]],
               mu_maxdiff=float(np.abs(mu1 - mu2).max()) if mu1.size == mu2.size else None, lap0_maxdiff=float(np.abs(l1 - l2).max()) if l1.size == l2.size else None,
               d2=a2["d2"], secs=round(time.time() - t0, 1))
    rec["pass_"] = bool(V1["dim"] == V2["dim"] and abs(cas2 - (4 * j * j + 8 * j)) < 1e-9 and cerr < 1e-9 and a1["homT_dims"] == a2["homT_dims"]
                        and rec["mu_maxdiff"] is not None and rec["mu_maxdiff"] < 1e-8 and rec["lap0_maxdiff"] < 1e-8)
    ok &= rec["pass_"]; out[str((j, j))] = rec; print(j, rec, flush=True)
json.dump(dict(validation=out, pass_=bool(ok)), open(os.path.join(HERE, "results145_level5_validation.json"), "w"), indent=1)
print("PASS" if ok else "FAIL")
