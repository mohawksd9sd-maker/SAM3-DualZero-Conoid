"""Doc 137f - level 5 of the formal expansion of the rate-1 squashing mode on the Atiyah-Witten cone, with a log-carrying
(polyhomogeneous) ansatz eta_k = r^k sum_j (log r)^j eta_{k,j}. Builds on doc 137e (sampled sections, exact power series).
Criteria: experiments/doc137f/criteria137f.json (commit cad8660, pushed before any code). Originator: Shawn Dykes. Free, local.
Every stage is a short separate process that saves to WORK137F and logs to /workspace/sam3-137f-progress.txt."""
import sys, os, json, math, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc137e"))
os.environ.setdefault("WORK137E", "/workspace/sam3-137e-work")         # reuse the validated doc-137e irrep files
import stage137e as SE
C = SE.C; K = SE.K; R = SE.R; S2 = SE.S2; A = SE.A
WORK = os.environ.get("WORK137F", "/workspace/sam3-137f-work"); os.makedirs(WORK, exist_ok=True)
PROG = "/workspace/sam3-137f-progress.txt"
SE.PROG = PROG                                                          # doc-137e stage helpers log here too
LNODES_A = [-1.0, 0.0, 1.0, 2.0]
LNODES_B = [-2.0, -0.5, 0.5, 1.5]
def wp(n): return os.path.join(WORK, n)
def checkpoint(msg):
    open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " " + msg + "\n"); print(msg, flush=True)


# ---------- log-carrying sections ----------
class LogSection:
    def __init__(self, parts=None): self.parts = parts or {}          # j -> core137e.Section
    def values(self, smp, L):
        out = np.zeros((len(smp.Xs), 35), complex)
        for j, sec in self.parts.items(): out += (L ** j) * sec.values(smp)
        return out
    def degree(self): return max([j for j, s in self.parts.items() if s.terms] + [0])


def save_ls(ls, fn): pickle.dump({j: [(irr["pq"], Am, c) for irr, Am, c in s.terms] for j, s in ls.parts.items()}, open(fn, "wb"))
def load_ls(fn): return LogSection({j: C.Section([(SE.load_irr(*pq), Am, c) for pq, Am, c in t]) for j, t in pickle.load(open(fn, "rb")).items()})


def eta1_ls(lam1):
    e1, _ = K.eta1(lam1); return LogSection({0: e1})


def etas_for(tag, lam1, N):
    return [eta1_ls(lam1)] + [load_ls(wp(f"{tag}_eta{k}.pkl")) for k in range(2, N)]


# ---------- the stacked log system ----------
def operators(pq, lam, D1):
    b, d = K._OPS[pq]; n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    D3 = S2.d_cone(d, 3, lam, n2, n3); D4 = S2.d_cone(d, 4, lam, n3, n4)
    D3p = S2.d_cone_dlam(d, 3, n2, n3); D4p = S2.d_cone_dlam(d, 4, n3, n4)
    Tp = C.theta_prime_hom(b, D1)
    return dict(M=np.vstack([D3, D4 @ Tp]), Mp=np.vstack([D3p, D4p @ Tp]), D4=D4, D4p=D4p, nz=D3.shape[0], n2=n2, n3=n3, n4=n4, b=b)


def stacked(op, svec, J):
    """svec: list of source coefficient vectors s_j (concatenated (s3, s4)), j = 0..d_S. Unknowns x_0..x_J. Rows by L-power j = 0..J (and
    j = d_S if d_S > J, so an unmatched source power shows up as a residual)."""
    M, Mp, D4, D4p, nz = op["M"], op["Mp"], op["D4"], op["D4p"], op["nz"]
    m, n = M.shape; dS = len(svec) - 1; P = max(J, dS)
    big = np.zeros(((P + 1) * m, (J + 1) * n), complex); rhs = np.zeros((P + 1) * m, complex)
    s = lambda j: svec[j] if j <= dS else np.zeros_like(svec[0])
    for j in range(P + 1):
        if j <= J: big[j * m:(j + 1) * m, j * n:(j + 1) * n] = M
        if j + 1 <= J: big[j * m:(j + 1) * m, (j + 1) * n:(j + 2) * n] = (j + 1) * Mp
        rhs[j * m + nz:(j + 1) * m] = -D4 @ s(j) - (j + 1) * (D4p @ s(j + 1))
    return big, rhs


def solve_log(op, svec, J):
    big, rhs = stacked(op, svec, J)
    r1, r2 = S2.solvable(big, rhs)
    x, *_ = np.linalg.lstsq(big, rhs, rcond=None)
    n = op["M"].shape[1]
    return dict(residual_lstsq=r1, residual_leftnull=r2, source_norm=float(np.linalg.norm(rhs))), [x[j * n:(j + 1) * n] for j in range(J + 1)], big, rhs


def hom_of(op, xj):
    b, n2 = op["b"], op["n2"]
    return A.emb(2, True) @ S2.to_hom(b[2], xj[:n2]) + A.emb(3, False) @ S2.to_hom(b[3], xj[n2:])


# ---------- stages ----------
def smp_for(N, cs, seed):
    ns = max(60, int(math.ceil(3 * sum(c["inv"].shape[1] * (len(K._OPS[c["pq"]][0][3]) + len(K._OPS[c["pq"]][0][4])) for c in cs) / 35)))
    return C.Sampler(C.sample_points(ns, 1000 * seed + N)), ns


def stage_src(tag, lam1, N, node, seed):
    """t^N coefficient at one numeric L node, all samples (way 1)"""
    fn = wp(f"{tag}_src{N}_node{node}.pkl")
    if os.path.exists(fn): return
    SE.derivs(); cs = SE.cands(N); smp, ns = smp_for(N, cs, seed)
    etas = etas_for(tag, lam1, N); L = LNODES_A[node]; t = time.time()
    vals = [e.values(smp, L) for e in etas]
    F = np.array([C.series_poly([C.PHI0] + [v[s] for v in vals], N)[N] for s in range(ns)])
    pickle.dump(dict(F=F, L=L, ns=ns), open(fn, "wb"))
    checkpoint(f"doc137f stage src [{tag}] level {N} node L={L:+.1f}: ns={ns} ({time.time() - t:.0f}s)")


def interp(Fs, Ls):
    Vd = np.vander(np.array(Ls), len(Ls), increasing=True)
    coef = np.linalg.solve(Vd, np.array([F.reshape(-1) for F in Fs]))
    return [c.reshape(Fs[0].shape) for c in coef]


def stage_solve(tag, lam1, N, seed, shift=0.0, n_random=3):
    fn = wp(f"{tag}_level{N}.pkl")
    if os.path.exists(fn): return
    D1 = SE.derivs(); cs = SE.cands(N); smp, ns = smp_for(N, cs, seed)
    Fs = [pickle.load(open(wp(f"{tag}_src{N}_node{i}.pkl"), "rb"))["F"] for i in range(len(LNODES_A))]
    coefs = interp(Fs, LNODES_A); scale = max(float(np.abs(c).max()) for c in coefs)
    rel = [float(np.abs(c).max()) / scale for c in coefs]
    dS = max(j for j, r in enumerate(rel) if r > 1e-10)
    deg_consistency = max(rel[dS + 1:] + [0.0])
    fits = []; fitres = []
    for j in range(dS + 1):
        fc, fr, cond = C.fit(coefs[j], smp, cs, K._OPS); fits.append(fc); fitres.append(fr)
    rng = np.random.default_rng(1000 * seed + N + 7)
    lam = N * lam1; recs = {}; parts = {}
    for irr in cs:
        pq = irr["pq"]
        for jd in range(irr["inv"].shape[1]):
            svec = [np.concatenate([fits[j].get(pq, {}).get(jd, {3: np.zeros(len(K._OPS[pq][0][3])), 4: np.zeros(len(K._OPS[pq][0][4]))})[k] for k in (3, 4)])
                    for j in range(dS + 1)]
            nrm = float(np.sqrt(sum(np.sum(np.abs(v) ** 2) for v in svec)))
            if nrm < 1e-11: continue
            op = operators(pq, lam, D1)
            rec = dict(casimir=irr["cas"], dim=irr["V"]["dim"], src_coef_norms=[float(np.linalg.norm(v)) for v in svec],
                       kernel_dim=int(op["M"].shape[1] - np.linalg.matrix_rank(op["M"], tol=1e-9 * np.linalg.norm(op["M"], 2))),
                       cokernel_dim=int(op["M"].shape[0] - np.linalg.matrix_rank(op["M"], tol=1e-9 * np.linalg.norm(op["M"], 2))))
            chosen = None
            for J in (dS, dS + 1, dS + 2):
                r, xs, big, rhs = solve_log(op, svec, J)
                rec[f"J{J}"] = r
                if chosen is None and r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8 and J <= dS + 1:
                    chosen = (J, xs, big)
            if chosen is None:                                   # keep the least-squares d_S + 1 solution so later stages can run (flagged)
                r, xs, big, rhs = solve_log(op, svec, dS + 1); chosen = (None, xs, big)
            J, xs, big = chosen; rec["J_min"] = J
            if shift:
                Kn = R.null(big)
                if Kn.shape[1]:
                    z = Kn @ (shift * (rng.normal(size=Kn.shape[1]) + 1j * rng.normal(size=Kn.shape[1]))); n = op["M"].shape[1]
                    xs = [x + z[j * n:(j + 1) * n] for j, x in enumerate(xs)]
            # B-in-kernel check for the top log part
            if len(xs) > 1 and np.linalg.norm(xs[-1]) > 1e-12:
                rec["top_log_part_in_kernel"] = float(np.linalg.norm(op["M"] @ xs[-1]) / np.linalg.norm(xs[-1]))
            rec["random_L0_source_J0"] = [solve_log(op, [rng.normal(size=len(svec[0])) + 1j * rng.normal(size=len(svec[0]))], 0)[0]["residual_lstsq"] for _ in range(n_random)]
            recs[f"{pq}#{jd}"] = rec
            e = np.zeros(irr["inv"].shape[1], complex); e[jd] = 1
            for j, x in enumerate(xs):
                if np.linalg.norm(x) > 1e-14: parts.setdefault(j, C.Section()).terms.append((irr, hom_of(op, x), e))
    ls = LogSection(parts); save_ls(ls, wp(f"{tag}_eta{N}.pkl"))
    out = dict(tag=tag, lam1=lam1, N=N, ns=ns, dS=dS, L_coef_rel=rel, degree_consistency=deg_consistency, fit_residuals=fitres, sectors=recs, fitc=fits)
    pickle.dump(out, open(fn, "wb"))
    Jmins = [r["J_min"] for r in recs.values()]
    checkpoint(f"doc137f stage solve [{tag}] level {N}: d_S={dS} degcons={deg_consistency:.1e} fit={max(fitres):.1e} J_min per sector="
               + " ".join(f"{k}:{r['J_min']}" for k, r in recs.items()) + f" eta{N} log degree={ls.degree()}")


# ---------- way 2 ----------
def stage_w2src(N, node, h="1e-15", dps=100, chunk=10):
    """mpmath central finite differences in t (step h and 2h for the error estimate) at way-2 L node, independent sample set B"""
    import way2137e as W2, mpmath as mp
    fn = wp(f"main_w2src{N}_node{node}.pkl")
    if os.path.exists(fn): return
    SE.derivs(); cs = SE.cands(N); main = pickle.load(open(wp(f"main_level{N}.pkl"), "rb")); ns = main["ns"]
    smpB = C.Sampler(C.sample_points(ns, 777000 + N)); L = LNODES_B[node]
    vals = [e.values(smpB, L) for e in etas_for("main", 1.0, N)]
    part = wp(f"main_w2src{N}_node{node}_partial.pkl")
    st = pickle.load(open(part, "rb")) if os.path.exists(part) else dict(F=[], F2=[])
    t = time.time(); hh = mp.mpf(h)
    for s_ in range(len(st["F"]), ns):
        phis = [C.PHI0] + [v[s_] for v in vals]
        st["F"].append(W2.coef_fd(phis, N, h=hh, dps=dps)); st["F2"].append(W2.coef_fd(phis, N, h=2 * hh, dps=dps))
        if len(st["F"]) % chunk == 0: pickle.dump(st, open(part, "wb"))
        if time.time() - t > 540: pickle.dump(st, open(part, "wb")); checkpoint(f"doc137f stage w2src level {N} node L={L:+.1f}: {len(st['F'])}/{ns} samples (chunk saved)"); return
    F, F2 = np.array(st["F"]), np.array(st["F2"])
    eps = float(np.abs(F - F2).max() / np.abs(F).max())
    pickle.dump(dict(F=F, eps_fd=eps, L=L, ns=ns), open(fn, "wb"))
    checkpoint(f"doc137f stage w2src level {N} node L={L:+.1f}: done, FD error estimate (h vs 2h) {eps:.1e}")


def stage_w2solve(N):
    import way2137e as W2
    fn = wp(f"main_way2_level{N}.pkl")
    if os.path.exists(fn): return
    D1 = SE.derivs(); cs = SE.cands(N); main = pickle.load(open(wp(f"main_level{N}.pkl"), "rb")); ns = main["ns"]
    smpB = C.Sampler(C.sample_points(ns, 777000 + N))
    w = [pickle.load(open(wp(f"main_w2src{N}_node{i}.pkl"), "rb")) for i in range(len(LNODES_B))]
    eps = max(x["eps_fd"] for x in w)
    coefs = interp([x["F"] for x in w], LNODES_B); scale = max(float(np.abs(c).max()) for c in coefs)
    rel = [float(np.abs(c).max()) / scale for c in coefs]
    dS = max(j for j, r in enumerate(rel) if r > max(1e-10, 100 * eps))
    fits = [C.fit(coefs[j], smpB, cs, K._OPS) for j in range(dS + 1)]
    part = wp(f"main_way2_level{N}_partial.pkl")
    sec = pickle.load(open(part, "rb")) if os.path.exists(part) else {}
    t = time.time()
    for key, r1 in main["sectors"].items():
        if key in sec: continue
        pq_s, jd = key.split("#"); pq = tuple(int(x) for x in pq_s.strip("()").split(",")); jd = int(jd)
        z = lambda pq: {3: np.zeros(len(K._OPS[pq][0][3])), 4: np.zeros(len(K._OPS[pq][0][4]))}
        sv2 = [np.concatenate([fits[j][0].get(pq, {}).get(jd, z(pq))[k] for k in (3, 4)]) for j in range(dS + 1)]
        sv1 = [np.concatenate([main["fitc"][j].get(pq, {}).get(jd, z(pq))[k] for k in (3, 4)]) for j in range(main["dS"] + 1)]
        nrm = math.sqrt(sum(np.linalg.norm(v) ** 2 for v in sv1))
        diff = math.sqrt(sum(np.linalg.norm(sv1[j] - (sv2[j] if j < len(sv2) else 0)) ** 2 for j in range(len(sv1)))) / nrm
        op = operators(pq, N * 1.0, D1); rec = dict(coef_rel_diff=float(diff))
        for J in (dS, dS + 1):
            big, rhs = stacked(op, sv2, J)
            rec[f"J{J}_mp_range_residual"] = W2.leftnull_pairing(big, rhs); rec[f"J{J}_lstsq"] = S2.solvable(big, rhs)[0]
        okJ = [J for J in (dS, dS + 1) if rec[f"J{J}_mp_range_residual"] < 1e-8]
        rec["J_min_way2"] = okJ[0] if okJ else None
        sec[key] = rec; pickle.dump(sec, open(part, "wb"))
        if time.time() - t > 540: checkpoint(f"doc137f stage w2solve level {N}: {len(sec)}/{len(main['sectors'])} sectors (chunk saved)"); return
    extra = {f"{pq}#{j}": float(np.sqrt(sum(np.sum(np.abs(v) ** 2) for v in cc.values()))) for pq, d in fits[0][0].items() for j, cc in d.items()
             if f"{pq}#{j}" not in main["sectors"]}
    out = dict(eps_fd=eps, dS=dS, L_coef_rel=rel, fit_residuals=[f[1] for f in fits], sectors=sec, unreached_sector_norms=extra,
               agreement_threshold=max(1e-8, 100 * eps))
    pickle.dump(out, open(fn, "wb"))
    checkpoint(f"doc137f stage w2solve level {N}: d_S={dS} eps_fd={eps:.1e} fit={max(out['fit_residuals']):.1e} max coef diff={max(v['coef_rel_diff'] for v in sec.values()):.1e} "
               + " ".join(f"{k}:J{v['J_min_way2']}" for k, v in sec.items()))


if __name__ == "__main__":
    cmd = sys.argv[1]; a = sys.argv[2:]
    if cmd == "src": stage_src(a[0], float(a[1]), int(a[2]), int(a[3]), int(a[4]))
    elif cmd == "irr": SE.stage_irr(int(a[0]), int(a[1]))
    elif cmd == "r0": SE.derivs(); SE.stage_r0(int(a[0]), int(a[1]), int(a[2]))
    elif cmd == "list": print(" ".join(f"{p},{q}" for p, q in SE.cand_pqs(int(a[0]))))
    elif cmd == "w2src": stage_w2src(int(a[0]), int(a[1]))
    elif cmd == "w2solve": stage_w2solve(int(a[0]))
    elif cmd == "solve": stage_solve(a[0], float(a[1]), int(a[2]), int(a[3]), shift=float(a[4]) if len(a) > 4 else 0.0)
