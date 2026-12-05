"""Doc 138b part V - dedicated free vacuum census (door two). Originator: Shawn Dykes.
Criteria: experiments/doc138b/criteria138b.json (commit 7f6b710, pushed before any code). Reuses the doc 138 model unchanged.

Design against the doc 138 runaway (all 240 doc 138 searches drifted to large volume, because minimising |grad V| rewards
V -> 0):
  * scale-invariant residual r = grad V * (Im T, Im T, 1, 1) / |V|, which does not go to zero at large volume;
  * two search routes per start: the F-term route (D_i W = 0, scaled by Im T / |W|, cheap) and the direct r route;
  * compact box Re T in [-3, 3], Im T in [0.3, 20] (criteria: enlarged to 20), Im Phi in [-5, 5]; bounded trust-region
    least squares; every end point is classified (vacuum / ran to Im T = 20 / other boundary / interior stall);
  * starts: on the slice T0 = T1 and T0 = S(T1), random interior, and near the doc 138 AdS point.
Vacua: rel. gradient < 1e-6 with the numpy gradient (way 1), re-verified with the mpmath gradient (way 2, < 1e-4, as doc 138).
Results are appended per job to census138b_jobs.jsonl so an interrupted run resumes where it stopped."""
import json, os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc138"))
import model138 as m
import select138 as s

FWS = ["FB_gluino", "FC_racetrack", "FD_xi_gluino", "FD_loop_gluino", "FD_xi_race", "FE_uplift_gluino", "FE_uplift_race"]
LB = np.array([-3.0] * 5 + [0.3] * 4 + [-5.0]); UB = np.array([3.0] * 5 + [20.0] * 4 + [5.0])
EX = json.load(open(os.path.join(HERE, "..", "doc138", "extra138.json")))["points"][0]
X138 = np.array(EX["x"])
P138 = {k: (tuple(v) if isinstance(v, list) else v) for k, v in EX["params"].items()}
JOBS = os.path.join(HERE, "census138b_jobs.jsonl")


def scale(x): return np.r_[x[5:9], x[5:9], 1.0, 1.0]


def r_crit(M, x):
    if not M.ok(x): return np.full(10, 1e3)
    V = M.V(x); g = m.grad_np(M, x)
    if not (np.isfinite(V) and np.all(np.isfinite(g))): return np.full(10, 1e3)
    return g * scale(x) / max(abs(V), 1e-12)


def r_F(M, x):
    if not M.ok(x): return np.full(10, 1e3)
    Kf, dKf, _ = m.kfuncs(M.p["K"], "np"); y = list(x[5:]) + [M.p["xi"], M.p["eps"]]
    z = [complex(x[i], x[5 + i]) for i in range(5)]
    w = M.W(z, m.NP); d = M.dW(z, m.NP); dK = dKf(*y)
    F = np.array([d[i] - 0.5j * dK[i] * w for i in range(5)]) * np.r_[x[5:9], 1.0] / max(abs(w), 1e-300)
    return np.r_[F.real, F.imag] if np.all(np.isfinite(F)) else np.full(10, 1e3)


def lsq(M, x0, fun, nfev):
    x0 = np.clip(x0, LB + 1e-6, UB - 1e-6)
    try:
        r = least_squares(lambda x: fun(M, x), x0, bounds=(LB, UB), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=nfev)
    except Exception:
        return None, np.inf
    return r.x, float(np.abs(r.fun).max())


def classify(x, rel):
    if x is None: return "error"
    if rel < 1e-6 and np.all(x[5:9] < UB[5] - 0.1) and np.all(x[5:9] > LB[5] + 0.01) and np.all(np.abs(x[:5]) < 2.99) and abs(x[9]) < 4.99:
        return "vacuum"
    if np.any(x[5:9] > UB[5] - 0.1): return "ran_to_ImT_20"
    if np.any(x[5:9] < LB[5] + 0.01) or np.any(np.abs(x[:5]) > 2.99) or abs(x[9]) > 4.99: return "other_boundary"
    return "interior_stall"


def search(M, x0):
    """F route then critical-point polish; else direct route. Returns (x, rel, class)."""
    best = None
    xf, rf = lsq(M, x0, r_F, 60)
    for xs in ([xf] if xf is not None and rf < 1e-3 else []) + [x0]:
        x, rr = lsq(M, xs, r_crit, 40)
        if x is None: continue
        rel = s.rel_crit(M, x)[0] if M.ok(x) else np.inf
        if best is None or rel < best[1]: best = (x, rel)
        if rel < 1e-6: break
    if best is None: return None, np.inf, "error"
    return best[0], best[1], classify(best[0], best[1])


def starts(rng):
    out = []
    for g, lab in ((s.I2, "slice_I"), (s.S, "slice_S")):
        x = None
        while x is None: x = s.slice_point(g)
        out.append((lab, x))
    for _ in range(2):
        out.append(("random", np.r_[rng.normal(0, .3, 5), rng.uniform(0.8, 4.0, 4), rng.uniform(-.3, .3)]))
    out.append(("near_AdS138", X138 + np.r_[rng.normal(0, .05, 5), rng.normal(0, .1, 4), rng.normal(0, .05)]))
    return out


def worker(job):
    fw, k = job
    seed = 13800 + 1000 * FWS.index(fw) + k
    s.rng = np.random.default_rng(seed); rng = np.random.default_rng(seed + 7)
    M = s.framework(fw); t = time.time()
    ends = []; vac = []
    for lab, x0 in starts(rng):
        if not M.ok(x0): ends.append(dict(start=lab, cls="start_invalid")); continue
        x, rel, cls = search(M, x0)
        ends.append(dict(start=lab, cls=cls, rel=float(rel)))
        if cls == "vacuum" and not any(np.allclose(x, np.array(v["x"]), atol=1e-5) for v in vac):
            vac.append(dict(x=x.tolist(), V=float(M.V(x)), rel_np=float(rel), start=lab))
    return dict(fw=fw, k=k, M=M.p, ends=ends, vacua=vac, seconds=round(time.time() - t, 1))


def control():
    M = m.Model(**P138); x0 = X138 + np.r_[0.03 * np.ones(5), 0.05 * np.ones(4), 0.02]
    x, rel, cls = search(M, x0)
    return dict(refound=bool(cls == "vacuum" and np.allclose(x, X138, atol=1e-6)), max_dev=float(np.abs(x - X138).max()), rel=float(rel), cls=cls)


def verify_mp(v):
    M = m.Model(**{k: (tuple(q) if isinstance(q, list) else q) for k, q in v["M"].items()}); x = np.array(v["x"])
    gm = m.grad_mp(M, x)
    return float(np.max(np.abs(gm * scale(x))) / max(abs(v["V"]), 1e-14))


def analyse(vac, rng):
    recs = []
    for v in vac:
        x = np.array(v["x"]); T0, T1, Ph = complex(x[0], x[5]), complex(x[1], x[6]), complex(x[4], x[9])
        d1, d2, gam = s.slice_distance(T0, T1); xk = complex(np.exp(2j * np.pi * Ph / T1))
        recs.append(dict(v, d_fd=float(d1), d_j=float(d2), gamma=gam.tolist(), higgs_class=bool(gam[0, 1] % 2 == 1 and gam[1, 1] % 2 == 0),
                         xk=[xk.real, xk.imag], at_mirror_Phi0=bool(abs(x[4]) < 1e-6 and abs(x[9]) < 1e-6)))
    n = len(recs)
    near = [r for r in recs if r["d_fd"] < 0.05]; near_j = [r for r in recs if r["d_j"] < 0.05]
    null = None
    if n >= 2:
        T0s = [complex(r["x"][0], r["x"][5]) for r in recs]; T1s = [complex(r["x"][1], r["x"][6]) for r in recs]
        null = float(np.mean([np.mean([s.slice_distance(T0s[p], T1s[i])[0] < 0.05 for i, p in enumerate(rng.permutation(n))]) for _ in range(200)]))
    frac = len(near) / n if n else None
    sel = bool(n and len(near) >= 5 and null is not None and frac >= 5 * max(null, 1e-12))
    ident = [r for r in near if abs(complex(*r["xk"]) + 1) < 0.05 and r["higgs_class"]]
    xs = np.array([complex(*r["xk"]) for r in recs])
    nonauto = [i for i, r in enumerate(recs) if not r["at_mirror_Phi0"]]
    share_all = max((float(np.mean(np.abs(xs - xs[i]) < 1e-3)) for i in nonauto), default=0.0)
    return dict(n_vacua=n, underpowered=bool(n < 20), n_near_fd=len(near), n_near_j=len(near_j), frac_near=frac, null_frac=null,
                selection_slice=sel, n_identification=len(ident), selection_identification=bool(len(ident) >= 5),
                n_at_mirror_point_Phi0=n - len(nonauto), top_share_nonautomatic_x=share_all, fourth_point_fixed=bool(share_all >= 0.8),
                d_fd_values=sorted(r["d_fd"] for r in recs), records=recs)


def main(n_per_fw=int(os.environ.get("N138B", 40)), procs=int(os.environ.get("P138B", 5))):
    t0 = time.time()
    ctrl = control(); print("control", ctrl, flush=True)
    done = set()
    if os.path.exists(JOBS):
        for line in open(JOBS):
            o = json.loads(line); done.add((o["fw"], o["k"]))
    jobs = [(fw, k) for k in range(n_per_fw) for fw in FWS if (fw, k) not in done]
    print("jobs to run", len(jobs), "already done", len(done), flush=True)
    with Pool(procs) as pool:
        for o in pool.imap_unordered(worker, jobs):
            with open(JOBS, "a") as f: f.write(json.dumps(o, default=str) + "\n")
            print(o["fw"], o["k"], [e["cls"] for e in o["ends"]], len(o["vacua"]), o["seconds"], round(time.time() - t0), flush=True)
    outs = [json.loads(l) for l in open(JOBS)]
    outs = [o for o in outs if o["k"] < n_per_fw]
    vac = []
    for o in outs:
        for v in o["vacua"]: vac.append(dict(v, fw=o["fw"], M=o["M"]))
    for v in vac: v["rel_mp"] = verify_mp(v)
    ver = [v for v in vac if v["rel_mp"] < 1e-4]
    ends = [e["cls"] for o in outs for e in o["ends"]]
    end_counts = {c: ends.count(c) for c in sorted(set(ends))}
    res = dict(originator="Shawn Dykes", criteria_commit="7f6b710", control=ctrl, n_param_sets=len(outs), n_starts=len(ends), end_point_classes=end_counts,
               per_fw={fw: sum(len(o["vacua"]) for o in outs if o["fw"] == fw) for fw in FWS},
               per_start_type={lab: sum(1 for v in vac if v["start"] == lab) for lab in ("slice_I", "slice_S", "random", "near_AdS138")},
               n_found_np=len(vac), n_verified_mp=len(ver), mp_rel_max=max((v["rel_mp"] for v in vac), default=None),
               analysis=analyse(ver, np.random.default_rng(1381)), seconds_this_call=round(time.time() - t0))
    a = res["analysis"]
    res["outcome"] = ("CENSUS_SELECTS" if (a["selection_slice"] or a["selection_identification"]) else
                      "UNDERPOWERED" if a["underpowered"] else "NOT_FOUND_WITHIN_FB_FE_CENSUS")
    if not ctrl["refound"] or len(ver) != len(vac): res["outcome"] = "UNDETERMINED"
    json.dump(res, open(os.path.join(HERE, "census138b.json"), "w"), indent=1, default=str)
    lines = ["doc 138b part V - dedicated vacuum census (originator: Shawn Dykes)",
             f"control (doc 138 AdS point re-found from a nearby start): {ctrl['refound']} (max dev {ctrl['max_dev']:.1e})",
             f"param sets {len(outs)}; starts {len(ends)}; end points {end_counts}",
             f"vacua numpy {len(vac)}, mpmath-verified {len(ver)} (max mp rel {res['mp_rel_max']}); per framework {res['per_fw']}; per start type {res['per_start_type']}",
             f"near slice: fd {a['n_near_fd']}, j {a['n_near_j']}; frac {a['frac_near']} vs permutation null {a['null_frac']}; identification hits {a['n_identification']}",
             f"at the automatic mirror point Phi=0: {a['n_at_mirror_point_Phi0']}; top non-automatic x share {a['top_share_nonautomatic_x']}",
             f"outcome {res['outcome']}"]
    open(os.path.join(HERE, "census138b_log.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
