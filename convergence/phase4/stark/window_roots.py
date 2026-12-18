"""STARK: Route B step (i) numerical check (PHASE2_REPORT section 5): indicial roots of the rate pencil M(lam) of C(S3xS3) inside
the weight window (lam1, 2*lam1) = (1.424429, 2.848858). For every sector (a>=b>=c, a+b+c even, a+b+c <= SMAX) with equivariant forms, scan
lam on a grid, find rank drops of M(lam) (kernel jump over the generic kernel), refine, and record the kernel jump and the genuine excess
(rate_check). Separately for the K-invariant family (a,a,0). Uses the validated lean builder."""
import json, time, sys
from common3 import *
from scipy.optimize import minimize_scalar
lam1 = (-7 + np.sqrt(97)) / 2; LO, HI = lam1, 2 * lam1
SMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 18
labs = [(a, b, c) for a in range(SMAX + 1) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and a + b + c <= SMAX]
labs.sort(key=lambda t: (sum(t), t)); out = dict(window=[LO, HI], SMAX=SMAX, sectors={}); t0 = time.time()
grid = np.linspace(LO - 0.02, HI + 0.02, 600)
for lab in labs:
    n = RT.homs(*lab)
    if all(x == 0 for x in n[:6]): continue
    op = build_lean3(lab); D3, D4, Tp, M = L.pencil(op)
    kgen = M(3.1416).shape[1] - L.svals_rank(M(3.1416))[0]
    def f(l):
        s = np.linalg.svd(M(l), compute_uv=False); s = np.sort(s)
        ncol = M(l).shape[1]; # singular values beyond min(rows,cols) count as zero
        allsv = np.concatenate([np.zeros(max(0, ncol - len(s))), s])
        return float(allsv[kgen] / s.max())
    vals = np.array([f(l) for l in grid]); roots = []
    for i in range(1, len(grid) - 1):
        if vals[i] <= vals[i - 1] and vals[i] <= vals[i + 1] and vals[i] < 0.05:
            r = minimize_scalar(f, bounds=(grid[i - 1], grid[i + 1]), method="bounded", options=dict(xatol=1e-13))
            if r.fun < 1e-7 and LO - 1e-9 <= r.x <= HI + 1e-9:
                rc = rate_check(op, [r.x])["rates"]; v = list(rc.values())[0]
                c = 1.5 * sum(x * (x + 2) for x in lab)
                roots.append(dict(lam=float(r.x), rel_sv=float(r.fun), kernel_jump=v["jump"], genuine_excess=v["excess"],
                                  gamma_root=bool(abs((r.x + 3) * (r.x + 4) - c) < 1e-6)))
    out["sectors"][str(lab)] = dict(cas=op["cas"], homs=n[:6], generic_kernel=kgen, min_rel_sv_on_grid=float(vals.min()), roots_in_window=roots, low_dim=op["low_dim"], inv_err=op["inv_err"])
    print(time.strftime("%H:%M:%S"), lab, "cas", op["cas"], "minsv %.2e" % vals.min(), "roots", [(round(r_["lam"], 6), r_["kernel_jump"], r_["genuine_excess"]) for r_ in roots], "(%.0fs)" % (time.time() - t0), flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "..", "results", "window_roots.json"), "w"), indent=1)
allr = sorted({round(r["lam"], 6) for s in out["sectors"].values() for r in s["roots_in_window"]})
Kr = sorted({round(r["lam"], 6) for k, s in out["sectors"].items() for r in s["roots_in_window"] if eval(k)[0] == eval(k)[1] and eval(k)[2] == 0})
out["all_roots_in_window"] = allr; out["K_family_roots_in_window"] = Kr
json.dump(out, open(os.path.join(HERE, "..", "..", "results", "window_roots.json"), "w"), indent=1); print("done all", allr, "K", Kr)
