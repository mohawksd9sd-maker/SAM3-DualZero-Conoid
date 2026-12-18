"""STARK: finish the S3xS3 seed-level pencil check (s3s3_pencil_check.py seed: rates j*lam1, j=1..6) on the 12 sectors the box run
skipped for size (dim > 400), using the validated lean builder. Same criteria as the original: excess == jump == predicted, H_ii, no grey."""
import json, time, sys
from common3 import *
lam1 = (-7 + np.sqrt(97)) / 2
SK = [(8,6,6),(8,8,4),(8,8,6),(10,6,6),(10,8,4),(12,6,4),(8,8,8),(10,8,6),(10,10,4),(12,6,6),(12,8,4),(12,10,2)]
labs = SK if len(sys.argv) < 2 else [tuple(int(x) for x in s.split(",")) for s in sys.argv[1:]]
outp = os.path.join(HERE, "..", "..", "results", "seed_big"); os.makedirs(outp, exist_ok=True)
for lab in labs:
    t = time.time(); n_exact = RT.homs(*lab)
    op = build_lean3(lab); n_num = [len(op["b"][k]) for k in range(6)]
    r = rate_check(op, [j * lam1 for j in range(1, 7)])
    r.update(homs_numeric=n_num, homs_exact=n_exact[:6], homs_match=bool(n_num == n_exact[:6]), dim=op["dim"], low_dim=op["low_dim"],
             inv_err=op["inv_err"], orth_err=op["orth_err"], diag_spin_mult={str(k): v for k, v in op["diag_spin_mult"].items()})
    ok = True
    for key, v in r["rates"].items():
        p = predicted(lab, v["lam"], n_exact); v["predicted_excess"] = p
        if p is not None and (v["excess"] != p or v["jump"] != p): ok = False
        if not v["H_ii"] or v["grey"]: ok = False
    r["all_as_predicted"] = ok and r["homs_match"]; r["secs"] = round(time.time() - t, 1)
    json.dump(r, open(os.path.join(outp, "sector_%d_%d_%d.json" % lab), "w"), indent=1)
    nz = {k: (v["excess"], v["jump"]) for k, v in r["rates"].items() if v["excess"] or v["jump"]}
    print(time.strftime("%H:%M:%S"), lab, "dim", op["dim"], "low", op["low_dim"], "homs", n_num, "match", r["homs_match"], "genKer", r["generic_kernel"], "rankY", r["generic_rankY"],
          "N2 %.1e" % r["N2_residual"], "inv %.1e" % op["inv_err"], "nonzero", nz, "ok", r["all_as_predicted"], "(%.1fs)" % r["secs"], flush=True)
