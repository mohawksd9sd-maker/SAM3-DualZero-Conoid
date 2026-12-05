"""Doc 137f - level 5 of the formal expansion of the rate-1 squashing mode on the Atiyah-Witten cone, with a log-carrying
(polyhomogeneous) ansatz eta_k = r^k sum_j (log r)^j eta_{k,j}. Builds on doc 137e (sampled sections, exact power series).
Criteria: experiments/doc137f/criteria137f.json (commit cad8660, pushed before any code). Originator: Shawn Dykes. Free, local.
Every stage is a short separate process that saves to WORK137F and logs to /workspace/sam3-137f-progress.txt."""
import sys, os, json, math, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "3")                                     # avoid BLAS oversubscription on the shared box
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


def eta1_ls(lam1, tag):
    """rate-lam1 first-order mode in the SAVED (0,2) basis, computed once per tag and stored: null-vector phases from SVD depend on BLAS
    threading, so recomputing eta1 in another process could change its phase relative to the stored eta2, eta3 (found and fixed, see log)"""
    fn = wp(f"{tag}_eta1.pkl")
    if not os.path.exists(fn):
        irr = SE.load_irr(0, 2); b, d = K._OPS[(0, 2)]
        Ahat = S2.mode(irr["V"], b, d, lam1)
        pickle.dump({0: [((0, 2), Ahat, np.ones(1, complex))]}, open(fn, "wb"))
        checkpoint(f"doc137f: eta1 for [{tag}] (lam1={lam1:.6f}) computed in the saved (0,2) basis and stored")
    return load_ls(fn)


def etas_for(tag, lam1, N):
    return [eta1_ls(lam1, tag)] + [load_ls(wp(f"{tag}_eta{k}.pkl")) for k in range(2, N)]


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


# ---------- assembly ----------
def _solv(r): return r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8
def _grey(r): return 1e-8 <= max(r["residual_lstsq"], r["residual_leftnull"]) <= 1e-6


def assemble(N=5):
    L = lambda tag, n: pickle.load(open(wp(f"{tag}_level{n}.pkl"), "rb"))
    res = {"originator": "Shawn Dykes", "criteria_commit": "cad8660", "level": N,
           "framework": "local formal polyhomogeneous expansion at the tip of C(CP3): eta_k = r^k sum_j (log r)^j eta_{k,j}; U(2)-invariant sections; holomorphically extended Hitchin map; rate-1 (2,0) mode only"}
    tol_ref = 1e-10
    # validation (i): level 4 against doc 137e
    e137 = json.load(open(os.path.join(HERE, "..", "doc137e", "results137e_level4.json")))["main_level"]["sectors"]
    m4 = L("main", 4)["sectors"]; v4 = []
    for k, r in e137.items():
        n = m4.get(k)
        v4.append(dict(sector=k, ref_source_norm=r["source_norm"], new_source_norm=n["J0"]["source_norm"] if n else None,
                       ref_homog=bool(r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8), new_J_min=n["J_min"] if n else None,
                       ref_log=(r.get("log_residual_lstsq"), r.get("log_residual_leftnull")), new_J1=n["J1"] if n else None))
    rel = lambda a, b: abs(a - b) / abs(a) if b is not None else 1.0
    ok_i = (len(v4) == len(m4) and all(rel(x["ref_source_norm"], x["new_source_norm"]) < tol_ref for x in v4)
            and all((x["new_J_min"] == 0) == x["ref_homog"] for x in v4) and all(x["new_J_min"] in (0, 1) for x in v4))
    # validation (ii): levels 2, 3
    vx = json.load(open(os.path.join(HERE, "..", "doc137e", "val137c_exact.json")))
    j137d = json.load(open(os.path.join(HERE, "..", "doc137d", "results137d.json")))["D4"]["sectors"]
    caslab = {"(0, 0)": 0.0, "(2, 0)": 20.0, "(2, 2)": 32.0, "(4, 0)": 56.0, "(4, 2)": 68.0, "(6, 0)": 108.0}
    m2, m3 = L("main", 2)["sectors"], L("main", 3)["sectors"]
    pick = lambda m, cas: [v for v in m.values() if abs(v["casimir"] - cas) < 1e-6]
    v2 = [dict(lab137c=k, ref=r["weighted_source_norm"], new=(pick(m2, r["casimir"]) or [{"J0": {"source_norm": None}}])[0]["J0"]["source_norm"]) for k, r in vx.items()]
    v3 = [dict(lab137d=k, ref=r["dirs"][0]["source_norm"], new=(pick(m3, caslab[k]) or [{"J0": {"source_norm": None}}])[0]["J0"]["source_norm"]) for k, r in j137d.items()]
    ok_ii = all(rel(x["ref"], x["new"]) < tol_ref for x in v2 + v3) and len(v2) == len(m2) and len(v3) == len(m3) \
        and all(r["J_min"] == 0 for r in list(m2.values()) + list(m3.values()))
    kern = [r.get("top_log_part_in_kernel") for r in m4.values() if r.get("top_log_part_in_kernel") is not None]
    ok_iii = bool(kern) and max(kern) < 1e-10
    fits = {n: max(L("main", n)["fit_residuals"]) for n in range(2, N + 1)}
    res["validation"] = dict(level4_vs_137e=v4, level2_vs_137c_exact=v2, level3_vs_137d=v3, B4_in_kernel=kern, fit_residuals=fits,
                             tolerance=f"{tol_ref} (references built with exact derivatives)", pass_=bool(ok_i and ok_ii and ok_iii and max(fits.values()) < 1e-10),
                             parts=dict(i=bool(ok_i), ii=bool(ok_ii), iii=bool(ok_iii)))
    r0 = {}
    for p, q in SE.cand_pqs(N):
        fn = os.path.join(SE.WORK, f"r0_{N}_{p}_{q}.json")
        if os.path.exists(fn): r0[str((p, q))] = json.load(open(fn))
    res["R0"] = dict(rate=N, irreps=r0, genuine=[k for k, v in r0.items() if v["genuine_w1"] > 0 or v["genuine_w2"] > 0])
    main = L("main", N); sec = main["sectors"]
    w2 = pickle.load(open(wp(f"main_way2_level{N}.pkl"), "rb"))
    thr = w2["agreement_threshold"]
    agree = (w2["dS"] == main["dS"] and all(w2["sectors"][k]["J_min_way2"] == sec[k]["J_min"] for k in sec)
             and max(v["coef_rel_diff"] for v in w2["sectors"].values()) < thr and max(w2["fit_residuals"]) < 1e-10
             and all(v < 1e-8 for v in w2["unreached_sector_norms"].values()))
    res["way2"] = dict(w2, agree=bool(agree))
    ctrl = {}
    for tag in ("ctrlA", "ctrlB"):
        runs = {n: L(tag, n) for n in range(2, N + 1)}
        ctrl[tag] = dict(lam1=runs[2]["lam1"], levels={n: dict(dS=r["dS"], J_min={k: v["J_min"] for k, v in r["sectors"].items()},
                                                            ok=all(v["J_min"] == r["dS"] for v in r["sectors"].values())) for n, r in runs.items()})
    res["controls_gauge_modes"] = dict(runs=ctrl, pass_=all(l["ok"] for c in ctrl.values() for l in c["levels"].values()))
    teeth = {k: min(r["random_L0_source_J0"]) for k, r in sec.items()}
    res["control_random_sources"] = dict(min_residual=teeth, pass_=bool(all(v > 1e-6 for v in teeth.values())))
    # log teeth: (a) doc-137e (4,0) sector J=0 fails, J=1 passes (from main level 4); (b) synthetic L^1 source in a non-resonant level-5 sector
    k40 = [k for k, r in m4.items() if r["J_min"] == 1]
    a_ok = len(k40) == 1 and not _solv(m4[k40[0]]["J0"]) and _solv(m4[k40[0]]["J1"])
    D1 = SE.derivs(); SE.cands(N); rng = np.random.default_rng(11)
    nonres = [k for k, r in sec.items() if r["J_min"] == main["dS"] and r["cokernel_dim"] == min(v["cokernel_dim"] for v in sec.values())]
    syn = {}
    for k in nonres[:3]:
        pq = tuple(int(x) for x in k.split("#")[0].strip("()").split(",")); op = operators(pq, float(N), D1)
        # synthetic L^1-carrying source built from a known log solution (x0, x1): closedness rows hold by construction
        b, d = K._OPS[pq]; nb2, nb3 = op["n2"], op["n3"]
        D3 = S2.d_cone(d, 3, float(N), nb2, nb3); D3p = S2.d_cone_dlam(d, 3, nb2, nb3); Tp = C.theta_prime_hom(b, D1)
        Z3 = R.null(D3); x1 = Z3 @ (rng.normal(size=Z3.shape[1]) + 1j * rng.normal(size=Z3.shape[1]))
        x0, *_ = np.linalg.lstsq(D3, -D3p @ x1, rcond=None); cons = float(np.linalg.norm(D3 @ x0 + D3p @ x1) / max(np.linalg.norm(D3p @ x1), 1e-300))
        sv = [-Tp @ x0, -Tp @ x1]
        syn[k] = dict(J0=solve_log(op, sv, 0)[0], J1=solve_log(op, sv, 1)[0], construction_residual=cons)
    res["control_log_teeth"] = dict(level4_resonant=dict(sector=k40, J0=m4[k40[0]]["J0"] if k40 else None, J1=m4[k40[0]]["J1"] if k40 else None, pass_=bool(a_ok)),
                                    synthetic=syn, pass_=bool(a_ok and syn and all(not _solv(v["J0"]) and _solv(v["J1"]) and v["construction_residual"] < 1e-10 for v in syn.values())))
    gs = L("shift", N)["sectors"]
    res["control_gauge_shift"] = dict(J_min_main={k: v["J_min"] for k, v in sec.items()}, J_min_shift={k: v["J_min"] for k, v in gs.items()},
                                      shifted=gs, pass_=bool(all(gs.get(k, {}).get("J_min") == v["J_min"] for k, v in sec.items())))
    res["degree"] = dict(dS_way1=main["dS"], dS_way2=w2["dS"], consistency_way1=main["degree_consistency"], L_coef_rel_way1=main["L_coef_rel"], L_coef_rel_way2=w2["L_coef_rel"],
                         pass_=bool(main["dS"] == w2["dS"] and main["degree_consistency"] < 1e-10))
    res["levels"] = {n: dict(dS=L("main", n)["dS"], sectors=L("main", n)["sectors"]) for n in range(2, N + 1)}
    grey = any(_grey(r[f"J{J}"]) for r in sec.values() for J in (main["dS"], main["dS"] + 1))
    two_internal = all((r[f"J{J}"]["residual_lstsq"] < 1e-8) == (r[f"J{J}"]["residual_leftnull"] < 1e-8) for r in sec.values() for J in (main["dS"], main["dS"] + 1))
    checks = dict(validation=res["validation"]["pass_"], way2=res["way2"]["agree"], gauge_modes=res["controls_gauge_modes"]["pass_"],
                  random=res["control_random_sources"]["pass_"], log_teeth=res["control_log_teeth"]["pass_"], shift=res["control_gauge_shift"]["pass_"],
                  degree=res["degree"]["pass_"], no_grey=not grey, two_internal=two_internal)
    res["checks"] = checks
    Js = [r["J_min"] for r in sec.values()]
    if not all(checks.values()): out = "UNDETERMINED"
    elif all(j == main["dS"] for j in Js): out = f"SURVIVES_ORDER_{N}"
    elif all(j is not None for j in Js): out = f"SURVIVES_ORDER_{N}_WITH_NEW_LOG"
    else: out = f"OBSTRUCTION_FOUND_AT_ORDER_{N}"
    res["outcome"] = out
    json.dump(res, open(os.path.join(HERE, f"results137f_level{N}.json"), "w"), indent=1, default=str)
    lines = [f"{k}: {v}" for k, v in checks.items()]
    lines.append(f"d_S way1={main['dS']} way2={w2['dS']}; eps_fd={w2['eps_fd']:.1e}; agreement threshold {thr:.1e}")
    lines.append("R0 genuine rate-%d modes among reached irreps: %s" % (N, res["R0"]["genuine"]))
    for k, r in sec.items():
        lines.append(f"  sector {k} cas={r['casimir']:.0f} ker/coker={r['kernel_dim']}/{r['cokernel_dim']} src|L^j|={['%.2e' % x for x in r['src_coef_norms']]} "
                     + " ".join(f"J{J}={r[f'J{J}']['residual_lstsq']:.1e}/{r[f'J{J}']['residual_leftnull']:.1e}" for J in (main['dS'], main['dS'] + 1, main['dS'] + 2))
                     + f" J_min={r['J_min']} | way2 diff={w2['sectors'][k]['coef_rel_diff']:.1e} J_min={w2['sectors'][k]['J_min_way2']}")
    lines.append(f"outcome {out}")
    open(os.path.join(HERE, f"log137f_level{N}.txt"), "w").write("\n".join(lines) + "\n")
    checkpoint(f"doc137f assemble level {N}: outcome {out}; checks {checks}")
    print("\n".join(lines))


if __name__ == "__main__":
    cmd = sys.argv[1]; a = sys.argv[2:]
    if cmd == "src": stage_src(a[0], float(a[1]), int(a[2]), int(a[3]), int(a[4]))
    elif cmd == "irr": SE.stage_irr(int(a[0]), int(a[1]))
    elif cmd == "r0": SE.derivs(); SE.stage_r0(int(a[0]), int(a[1]), int(a[2]))
    elif cmd == "list": print(" ".join(f"{p},{q}" for p, q in SE.cand_pqs(int(a[0]))))
    elif cmd == "w2src": stage_w2src(int(a[0]), int(a[1]))
    elif cmd == "w2solve": stage_w2solve(int(a[0]))
    elif cmd == "assemble": assemble(int(a[0]) if a else 5)
    elif cmd == "solve": stage_solve(a[0], float(a[1]), int(a[2]), int(a[3]), shift=float(a[4]) if len(a) > 4 else 0.0)
