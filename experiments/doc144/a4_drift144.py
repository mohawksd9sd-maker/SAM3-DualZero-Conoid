"""Doc 144 A4: drift test of the two doc 138b census vacua with Phi != 0, with three automatic (Phi = 0) vacua as control.
Originator: Shawn Dykes. Criteria: criteria144.json (commit 5f6d48b). Reuses the doc 138 model and doc 138b search code unchanged.
Resumable: each job is appended to a4_jobs.jsonl; progress lines go to /workspace/sam3-fourth-progress.txt."""
import copy, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc138")); sys.path.insert(0, os.path.join(HERE, "..", "doc138b"))
import model138 as m
import select138 as s
import census138b as cb

JOBS = os.path.join(HERE, "a4_jobs.jsonl")
PROG = "/workspace/sam3-fourth-progress.txt"
REL = 1e-2


def log(msg):
    with open(PROG, "a") as f: f.write(time.strftime("%Y-%m-%d %H:%M:%S %Z ") + "doc144 A4: " + msg + "\n")


def mk(P):
    P = copy.deepcopy(P)
    for kk in ("Na",):
        if kk in P: P[kk] = tuple(P[kk])
    for kk in ("gluino", "uplift", "race"):
        if kk in P: P[kk] = tuple(P[kk])
    return m.Model(**P)


def params(P):
    out = [("c", None)]
    if "gluino" in P: out.append(("gluino", 0))
    if P.get("K") == "xi": out.append(("xi", None))
    if "uplift" in P: out.append(("uplift", 0))
    if "race" in P: out += [("race", 0), ("race", 2), ("race", 4)]
    return out


def perturb(P, name, idx, f):
    Q = copy.deepcopy(P)
    if idx is None: Q[name] = Q[name] * f
    else:
        L = list(Q[name]); L[idx] = L[idx] * f; Q[name] = L
    return Q


def knob(x):
    Ph = complex(x[4], x[9]); T1 = complex(x[1], x[6])
    return Ph / T1, x[9] / x[6]


def resolve(M, x0):
    x, _ = cb.lsq(M, np.array(x0), cb.r_crit, 300)
    if x is None or not M.ok(x): return None, np.inf
    return x, s.rel_crit(M, x)[0]


def hessian(M, x, d=1e-3):
    H = np.zeros((10, 10))
    for j in range(10):
        e = np.zeros(10); e[j] = d
        H[:, j] = (m.grad_np(M, x + e) - m.grad_np(M, x - e)) / (2 * d)
    return 0.5 * (H + H.T)


def main():
    recs = json.load(open(os.path.join(HERE, "..", "doc138b", "census138b.json")))["analysis"]["records"]
    off = [r for r in recs if not r["at_mirror_Phi0"]]
    auto = []
    for r in recs:
        if r["at_mirror_Phi0"] and r["fw"] not in [a["fw"] for a in auto]: auto.append(r)
        if len(auto) == 3: break
    targets = [("off%d" % i, r) for i, r in enumerate(off)] + [("auto%d" % i, r) for i, r in enumerate(auto)]
    done = set()
    if os.path.exists(JOBS):
        for line in open(JOBS): done.add(json.loads(line)["job"])
    log(f"start; {len(targets)} vacua, {len(done)} jobs already done")
    for tag, r in targets:
        P = r["M"]; x0 = np.array(r["x"]); M0 = mk(P)
        k0, y0 = knob(x0)
        H = None
        for name, idx in params(P):
            for sgn in (+1, -1):
                job = f"{tag}:{name}:{idx}:{sgn}"
                if job in done: continue
                f = 1 + sgn * REL
                M1 = mk(perturb(P, name, idx, f))
                x1, rel = resolve(M1, x0)
                rec = dict(job=job, tag=tag, fw=r["fw"], param=name, idx=idx, factor=f, rel=float(rel), converged=bool(rel < 1e-6))
                if rec["converged"]:
                    k1, y1 = knob(x1)
                    rec.update(dkappa=abs(k1 - k0), dyL=float(y1 - y0), kappa0=[k0.real, k0.imag], kappa1=[k1.real, k1.imag],
                               Phi0=abs(complex(x0[4], x0[9])), Phi1=abs(complex(x1[4], x1[9])))
                    # way 2: linear response
                    if H is None: H = hessian(M0, x0)
                    Mp = mk(perturb(P, name, idx, 1 + 1e-4)); Mm = mk(perturb(P, name, idx, 1 - 1e-4))
                    lam0 = (P[name] if idx is None else P[name][idx])
                    dg = (m.grad_np(Mp, x0) - m.grad_np(Mm, x0)) / (2e-4 * lam0)
                    dx = -np.linalg.solve(H, dg) * (lam0 * (f - 1))
                    kp, _ = knob(x0 + dx)
                    rec.update(dkappa_linear=abs(kp - k0), dkappa_linear_vs_fd=abs((kp - k0) - (k1 - k0)))
                with open(JOBS, "a") as fh: fh.write(json.dumps(rec) + "\n")
                log(f"{job} converged={rec['converged']} dkappa={rec.get('dkappa')} lin={rec.get('dkappa_linear')}")
    log("all jobs done")


def analyse():
    rows = [json.loads(l) for l in open(JOBS)]
    out = {}
    for tag in sorted({r["tag"] for r in rows}):
        rr = [r for r in rows if r["tag"] == tag]; conv = [r for r in rr if r["converged"]]
        dk = [r["dkappa"] for r in conv]
        big = [r for r in conv if r["dkappa"] > 1e-5]
        agree = all(r["dkappa_linear_vs_fd"] <= 0.3 * r["dkappa"] for r in big)
        if tag.startswith("off"):
            verdict = "PINNED" if conv and max(dk) < 1e-7 else ("DRIFTS" if big else "UNDETERMINED")
        else:
            verdict = "CONTROL_PASS" if conv and max(r["Phi1"] for r in conv) < 1e-7 else "CONTROL_FAIL"
        out[tag] = dict(fw=rr[0]["fw"], n_jobs=len(rr), n_converged=len(conv), max_dkappa=max(dk) if dk else None,
                        min_dkappa=min(dk) if dk else None, linear_response_agrees=bool(agree), verdict=verdict,
                        max_Phi_after=max(r["Phi1"] for r in conv) if conv else None)
    offv = [v["verdict"] for k, v in out.items() if k.startswith("off")]
    ctrl = all(v["verdict"] == "CONTROL_PASS" for k, v in out.items() if k.startswith("auto"))
    lin = all(v["linear_response_agrees"] for k, v in out.items() if k.startswith("off"))
    out["summary"] = dict(off_verdicts=offv, control_pass=bool(ctrl), linear_agree=bool(lin),
                          pass_=bool(ctrl and lin and all(v == "DRIFTS" for v in offv)),
                          pinned_found=bool(any(v == "PINNED" for v in offv)))
    json.dump(out, open(os.path.join(HERE, "a4_results144.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "analyse":
        print(json.dumps(analyse(), indent=1))
    else:
        main(); print(json.dumps(analyse(), indent=1))
