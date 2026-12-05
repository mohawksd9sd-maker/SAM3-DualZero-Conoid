"""Doc 137e staged runner: every stage is a separate short process that saves its output to disk (work dir), so an
interruption loses at most one stage. Originator: Shawn Dykes. Criteria: criteria137e.json (commit 308f18e)."""
import sys, os, json, math, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import core137e as C
import chain137e as K
A = C.A; R = C.R; S2 = C.S2; nk = C.nk; G = C.G
WORK = os.environ.get("WORK137E", "/workspace/sam3-137e-work")
os.makedirs(WORK, exist_ok=True)
PROG = "/workspace/sam3-137e-progress.txt"
def wpath(name): return os.path.join(WORK, name)
def checkpoint(msg):
    open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " " + msg + "\n"); print(msg, flush=True)


# ---------- irreps without forming the big tensor-product matrices ----------
def factors(p, q):
    out = []
    if p: out.append(nk.fock(4, p))
    if q: out.append(nk.sym_of(nk.V5, 5, q))
    return out


def _hw_of(r, d):
    H1 = -1j * r(np.diag([1j, 0, -1j, 0])); H2 = -1j * r(np.diag([0, 1j, 0, -1j]))
    a1, Q1 = np.linalg.eigh((H1 + H1.conj().T) / 2); Ps = Q1[:, np.abs(a1 - a1.max()) < 1e-6]
    h2 = Ps.conj().T @ H2 @ Ps; a2, Q2 = np.linalg.eigh((h2 + h2.conj().T) / 2)
    assert np.sum(np.abs(a2 - a2.max()) < 1e-6) == 1
    return Ps @ Q2[:, np.argmax(a2)], (a1.max(), a2.max())


class KronRep:
    """action of r_A(X) (x) 1 + 1 (x) r_B(X) on columns, without forming the product matrix"""
    def __init__(self, fs):
        self.fs = fs; self.dims = [d for _, d in fs]; self.D = int(np.prod(self.dims))
    def apply(self, X, Vc):
        if len(self.fs) == 1: return self.fs[0][0](X) @ Vc
        (ra, da), (rb, db) = self.fs; n = Vc.shape[1]
        T = Vc.reshape(da, db, n)
        return (np.einsum('ij,jkn->ikn', ra(X), T) + np.einsum('kl,iln->ikn', rb(X), T)).reshape(self.D, n)


def build_irrep(p, q):
    """top piece of Sym^p C^4 (x) Sym^q V5 (the doc 137b irrep(p,q) piece), via the product highest-weight vector"""
    if (p, q) == (0, 0): return None
    fs = factors(p, q); kr = KronRep(fs)
    hws = [_hw_of(r, d) for r, d in fs]
    hw = hws[0][0] if len(hws) == 1 else np.kron(hws[0][0], hws[1][0])
    S = (hw / np.linalg.norm(hw))[:, None]; frontier = S
    while frontier.shape[1]:
        new = np.hstack([kr.apply(X, frontier) for X in G.all]); new = new - S @ (S.conj().T @ new); new = new - S @ (S.conj().T @ new)
        Uq, sq, _ = np.linalg.svd(new, full_matrices=False); keep = Uq[:, sq > 1e-9 * max(1.0, sq[0] if sq.size else 1.0)]
        S = np.hstack([S, keep]); frontier = keep
    return S


def rep_from_S(p, q, S):
    if (p, q) == (0, 0):
        V, _, _ = R.irrep(0, 0); return V
    kr = KronRep(factors(p, q))
    f = lambda X: S.conj().T @ kr.apply(X, S)
    return {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": S.shape[1], "f": f}


def stage_irr(p, q):
    fn = wpath(f"irr_{p}_{q}.pkl")
    if os.path.exists(fn): return
    t = time.time()
    S = build_irrep(p, q)
    V = rep_from_S(p, q, S)
    mats = [V["f"](X) for X in G.all]; cas = float(np.real(np.trace(-sum(M @ M for M in mats))) / V["dim"])
    N = R.null(np.vstack([V["f"](X) for X in R.CS])) if V["dim"] > 1 else np.ones((1, 1), complex)
    sw = R.inv_counts(V)
    rec = dict(pq=(p, q), S=S, cas=cas, inv=N, swap=sw, dim=V["dim"])
    if N.shape[1]:
        b, d = C.link_ops_hw(V); rec.update(b=b, d=d)
    pickle.dump(rec, open(fn, "wb"))
    checkpoint(f"doc137e stage irr {(p, q)} dim={V['dim']} cas={cas:.3f} u2inv={N.shape[1]} swap(u2,even)={sw} homs={[len(rec['b'][k]) for k in range(6)] if N.shape[1] else '-'} ({time.time() - t:.0f}s)")


def load_irr(p, q):
    if (p, q) in C._IRR: return C._IRR[(p, q)]
    rec = pickle.load(open(wpath(f"irr_{p}_{q}.pkl"), "rb"))
    V = rep_from_S(p, q, rec["S"])
    irr = dict(V=V, lab=None, cas=rec["cas"], inv=rec["inv"], pq=(p, q), swap=rec["swap"])
    C._IRR[(p, q)] = irr
    if "b" in rec:
        K._OPS[(p, q)] = (rec["b"], rec["d"]); V["_b"] = rec["b"]
    return irr


def stage_e0(p, q):
    """pre-registered check: highest-weight Hom_H basis against doc 137b homH (projector onto the same space)"""
    fn = wpath(f"e0_{p}_{q}.json")
    if os.path.exists(fn): return
    V = rep_from_S(p, q, build_irrep(p, q) if (p, q) != (0, 0) else None)
    out = []
    for k in range(6):
        b1 = nk.homH(V, k); b2 = C.homH_hw(V, k)
        P1 = sum(np.einsum('ij,kl->ijkl', B, B.conj()) for B in b1) if b1 else 0
        P2 = sum(np.einsum('ij,kl->ijkl', B, B.conj()) for B in b2) if b2 else 0
        out.append(dict(k=k, dims=(len(b1), len(b2)), proj_diff=float(np.abs(P1 - P2).max()) if (b1 or b2) else 0.0))
    json.dump(dict(pq=str((p, q)), cases=out, pass_=all(o["dims"][0] == o["dims"][1] and o["proj_diff"] < 1e-9 for o in out)), open(fn, "w"))
    checkpoint(f"doc137e stage E0 homH check {(p, q)}: " + " ".join(f"k{o['k']}:{o['dims']}/{o['proj_diff']:.1e}" for o in out))


def cand_pqs(N):
    return [(p, q) for q in range(0, 2 * N + 1) for p in range(0, 2 * N + 1 - q, 2)]


def cands(N):
    out = []
    for p, q in cand_pqs(N):
        irr = load_irr(p, q)
        if irr["inv"].shape[1]: out.append(irr)
    return out


def derivs():
    fn = wpath("derivs.pkl")
    if not os.path.exists(fn):
        import taylor137d as TX
        pickle.dump(TX.derivs_exact(C.PHI0), open(fn, "wb")); checkpoint("doc137e stage derivs (exact Taylor-mode Theta', Theta'') saved")
    f0, D1, H = pickle.load(open(fn, "rb")); S2._cache["d"] = (f0, D1, H, (0, 0)); return D1


def stage_r0(p, q, N):
    fn = wpath(f"r0_{N}_{p}_{q}.json")
    if os.path.exists(fn): return
    irr = load_irr(p, q)
    if not irr["inv"].shape[1]: return
    nk.homH = lambda V, k: V["_b"][k]
    an = R.analyse(irr["V"], [float(N)]); rr = list(an["rates"].values())[0]
    out = dict(pq=str((p, q)), casimir=irr["cas"], dim=irr["V"]["dim"], u2_inv_swap_even=irr["swap"], **{k: rr[k] for k in ("mu", "S_eig", "S_sys", "genuine_w1", "genuine_w2", "gauge_w1", "gauge_w2")})
    json.dump(out, open(fn, "w"), default=str)
    checkpoint(f"doc137e stage R0 rate {N} {(p, q)}: genuine (w1,w2)=({rr['genuine_w1']},{rr['genuine_w2']}) S_sys={rr['S_sys']} swap(u2,even)={irr['swap']}")


# ---------- sections on disk ----------
def save_section(sec, fn):
    pickle.dump([(irr["pq"], Am, c) for irr, Am, c in sec.terms], open(fn, "wb"))


def load_section(fn):
    return C.Section([(load_irr(*pq), Am, c) for pq, Am, c in pickle.load(open(fn, "rb"))])


def stage_level(tag, lam1, N, shift_level=0, seed=1, n_random=3):
    fn = wpath(f"{tag}_level{N}.pkl")
    if os.path.exists(fn): return
    D1 = derivs()
    e1, _ = K.eta1(lam1); etas = [e1] + [load_section(wpath(f"{tag}_eta{k}.pkl")) for k in range(2, N)]
    cs = cands(N)
    rng = np.random.default_rng(1000 * seed + N)
    ns = max(60, int(math.ceil(3 * sum(c["inv"].shape[1] * (len(K._OPS[c["pq"]][0][3]) + len(K._OPS[c["pq"]][0][4])) for c in cs) / 35)))
    smp = C.Sampler(C.sample_points(ns, 1000 * seed + N))
    eN, recs, info, F, fitc = K.level(N, lam1, etas, smp, cs, D1, rng, n_random=n_random, shift=(0.3 if shift_level == N else 0.0))
    save_section(eN, wpath(f"{tag}_eta{N}.pkl"))
    pickle.dump(dict(tag=tag, lam1=lam1, N=N, info=info, sectors=recs, fitc=fitc, seed=seed, ns=ns), open(fn, "wb"))
    okN = all(r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8 for r in recs.values())
    checkpoint(f"doc137e stage level {N} [{tag}, lam1={lam1:.6f}]: fit_res={info['fit_residual']:.2e} ns={ns} solvable={okN} worst="
               f"{max(max(r['residual_lstsq'], r['residual_leftnull']) for r in recs.values()):.1e} ({info['secs']}s)")


# ---------- way 2 and assembly ----------
def stage_way2(N, nsB=None):
    fn = wpath(f"way2_level{N}.pkl")
    if os.path.exists(fn): return
    import way2137e as W2
    D1 = derivs(); main = pickle.load(open(wpath(f"main_level{N}.pkl"), "rb"))
    e1, _ = K.eta1(1.0); etas = [e1] + [load_section(wpath(f"main_eta{k}.pkl")) for k in range(2, N)]
    cs = cands(N); ns = nsB or main["ns"]
    smpB = C.Sampler(C.sample_points(ns, 777))
    vals = [e.values(smpB) for e in etas]
    part = wpath(f"way2_level{N}_FB_partial.pkl")
    FB = pickle.load(open(part, "rb")) if os.path.exists(part) else []
    t = time.time()
    for s in range(len(FB), ns):
        FB.append(W2.coef_fd([C.PHI0] + [v[s] for v in vals], N, dps=(70 if N <= 4 else 95)))
        if s % 10 == 9: pickle.dump(FB, open(part, "wb"))
    FB = np.array(FB); pickle.dump(list(FB), open(part, "wb"))
    FS = np.array([C.series_poly([C.PHI0] + [v[s] for v in vals], N)[N] for s in range(ns)])
    c2, fres2, cond2 = C.fit(FB, smpB, cs, K._OPS)
    c1 = main["fitc"]; diffs, sec = {}, {}
    for key in main["sectors"]:
        pq_s, j = key.split("#"); pq = tuple(int(x) for x in pq_s.strip("()").split(",")); j = int(j)
        a = np.concatenate([c1[pq][j][3], c1[pq][j][4]]); b = np.concatenate([c2[pq][j][3], c2[pq][j][4]])
        diffs[key] = float(np.linalg.norm(a - b) / np.linalg.norm(a))
        bW, dW = K._OPS[pq]; n2, n3, n4 = len(bW[2]), len(bW[3]), len(bW[4])
        D3 = S2.d_cone(dW, 3, float(N), n2, n3); D4 = S2.d_cone(dW, 4, float(N), n3, n4)
        M = np.vstack([D3, D4 @ C.theta_prime_hom(bW, D1)])
        rhs2 = np.concatenate([np.zeros(D3.shape[0]), -D4 @ b])
        sec[key] = dict(leftnull_mp=W2.leftnull_pairing(M, rhs2), lstsq_float=S2.solvable(M, rhs2)[0])
        if sec[key]["leftnull_mp"] > 1e-8:          # log ansatz r^N (A + log r B), same system as way 1, mpmath left null space
            Tp = C.theta_prime_hom(bW, D1)
            Mp = np.vstack([S2.d_cone_dlam(dW, 3, n2, n3), S2.d_cone_dlam(dW, 4, n3, n4) @ Tp])
            big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
            rb = np.concatenate([rhs2, np.zeros_like(rhs2)])
            sec[key].update(log_leftnull_mp=W2.leftnull_pairing(big, rb), log_lstsq_float=S2.solvable(big, rb)[0])
    # sectors not reached by way 1 must also be empty in way 2
    extra = {f"{pq}#{j}": float(np.sqrt(sum(np.sum(np.abs(v) ** 2) for v in cc.values()))) for pq, d in c2.items() for j, cc in d.items()
             if f"{pq}#{j}" not in main["sectors"]}
    out = dict(ns=ns, pointwise_fd_vs_series_rel=float(np.abs(FB - FS).max() / np.abs(FS).max()), fit_residual=fres2, fit_cond=cond2,
               coef_rel_diff=diffs, sectors=sec, unreached_sector_norms_way2=extra, secs=round(time.time() - t, 1))
    pickle.dump(out, open(fn, "wb"))
    checkpoint(f"doc137e stage way2 level {N}: fd-vs-series {out['pointwise_fd_vs_series_rel']:.1e}, fit_res {fres2:.1e}, max coef diff {max(diffs.values()):.1e}, "
               f"max mp left-null {max(v['leftnull_mp'] for v in sec.values()):.1e} ({out['secs']}s)")


def stage_val137c():
    """doc 137c level-2 tensor construction (second137c.second_order) rerun with the exact Taylor-mode Theta'' instead of its
    finite-difference Hessian, to separate reference error from method error in the E0 validation"""
    fn = wpath("val137c_exact.json")
    if os.path.exists(fn): return
    derivs()
    V, lab, cas = R.irrep(0, 2); b, d = S2.link_ops(V); Ahat = S2.mode(V, b, d, 1.0)
    v0 = R.null(np.vstack([V["f"](X) for X in R.CS]))[:, 0]
    so, cov = S2.second_order(V, Ahat, v0, 1.0)
    out = {k: dict(casimir=r["casimir"], weighted_source_norm=r["source_norm"] * r["u_norm"], residual_lstsq=r["residual_lstsq"]) for k, r in so.items()}
    json.dump(out, open(fn, "w"), indent=1)
    checkpoint("doc137e stage val137c: doc 137c construction with exact Theta'': " + " ".join(f"{k}:{v['weighted_source_norm']:.15f}" for k, v in out.items()))


def _ok(recs): return all(r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8 for r in recs.values())
def _logok(recs): return all((r["residual_lstsq"] < 1e-8 and r["residual_leftnull"] < 1e-8) or
                             (r.get("log_residual_lstsq", 1) < 1e-8 and r.get("log_residual_leftnull", 1) < 1e-8) for r in recs.values())
def _grey(recs): return any(1e-8 <= max(r["residual_lstsq"], r["residual_leftnull"]) <= 1e-6 or
                            ("log_residual_lstsq" in r and 1e-8 <= max(r["log_residual_lstsq"], r["log_residual_leftnull"]) <= 1e-6) for r in recs.values())


def assemble(N):
    L = lambda tag, n: pickle.load(open(wpath(f"{tag}_level{n}.pkl"), "rb"))
    res = {"originator": "Shawn Dykes", "criteria_commit": "308f18e", "level": N, "framework": "local formal expansion at the tip of C(CP3), U(2)-invariant sections, complexified (holomorphic) Hitchin functional, rate-1 (2,0) mode only"}
    e0 = [json.load(open(wpath(f"e0_{p}_{q}.json"))) for p, q in [(0, 0), (0, 2), (4, 0), (0, 4), (2, 2), (4, 2)] if os.path.exists(wpath(f"e0_{p}_{q}.json"))]
    res["E0_homH_check"] = dict(cases=e0, pass_=bool(len(e0) == 6 and all(x["pass_"] for x in e0)))
    j137c = json.load(open(os.path.join(HERE, "..", "doc137c", "results137c.json")))["C3"]["sectors"]
    j137d = json.load(open(os.path.join(HERE, "..", "doc137d", "results137d.json")))["D4"]["sectors"]
    m2, m3 = L("main", 2)["sectors"], L("main", 3)["sectors"]
    v2 = []
    for lab, r in j137c.items():
        m = [v for v in m2.values() if abs(v["casimir"] - r["casimir"]) < 1e-6]
        v2.append(dict(lab137c=lab, casimir=r["casimir"], ref=r["source_norm"] * r["u_norm"], new=m[0]["source_norm"] if m else None))
    caslab = {"(0, 0)": 0.0, "(2, 0)": 20.0, "(2, 2)": 32.0, "(4, 0)": 56.0, "(4, 2)": 68.0, "(6, 0)": 108.0}
    v3 = []
    for lab, r in j137d.items():
        m = [v for v in m3.values() if abs(v["casimir"] - caslab[lab]) < 1e-6]
        v3.append(dict(lab137d=lab, casimir=caslab[lab], ref=r["dirs"][0]["source_norm"], new=m[0]["source_norm"] if m else None,
                       ker_coker_ref=[r["kernel_dim"], r["cokernel_dim"]], ker_coker_new=[m[0]["kernel_dim"], m[0]["cokernel_dim"]] if m else None))
    rel = lambda a, b: abs(a - b) / abs(a) if b is not None else 1.0
    fits = {n: L("main", n)["info"]["fit_residual"] for n in range(2, N + 1)}
    res["E0_validation"] = dict(level2_vs_137c=v2, level3_vs_137d=v3, max_rel_diff=max(rel(x["ref"], x["new"]) for x in v2 + v3), fit_residuals=fits,
                                note="doc 137c records source norms per unit invariant vector; multiplied by its u_norm for comparison",
                                pass_=bool(all(rel(x["ref"], x["new"]) < 1e-10 for x in v2 + v3) and all(x["ker_coker_ref"] == x["ker_coker_new"] for x in v3)
                                           and len(m2) == len(v2) and len(m3) == len(v3) and _ok(m2) and _ok(m3) and max(fits.values()) < 1e-10))
    vfn = wpath("val137c_exact.json")
    if os.path.exists(vfn):
        vx = json.load(open(vfn)); v2x = []
        for lab, r in vx.items():
            m = [v for v in m2.values() if abs(v["casimir"] - r["casimir"]) < 1e-6]
            v2x.append(dict(lab137c=lab, casimir=r["casimir"], ref_exact=r["weighted_source_norm"], new=m[0]["source_norm"] if m else None))
        ex_ok = bool(len(v2x) == len(m2) and all(rel(x["ref_exact"], x["new"]) < 1e-10 for x in v2x))
        res["E0_validation"].update(level2_vs_137c_code_with_exact_derivatives=v2x, max_rel_diff_exact_reference=max(rel(x["ref_exact"], x["new"]) for x in v2x),
                                    pass_with_exact_reference=bool(ex_ok and all(rel(x["ref"], x["new"]) < 1e-10 for x in v3) and all(x["ker_coker_ref"] == x["ker_coker_new"] for x in v3)
                                                                   and _ok(m2) and _ok(m3) and max(fits.values()) < 1e-10),
                                    deviation="literal rule compares with doc 137c's recorded numbers, which used a finite-difference Hessian (error ~2e-9, doc 137d D1); "
                                              "pass_with_exact_reference reruns the doc 137c code with the exact Theta'' used by docs 137d/137e")
    r0 = {}
    for p, q in cand_pqs(N):
        fn = wpath(f"r0_{N}_{p}_{q}.json")
        if os.path.exists(fn): r0[str((p, q))] = json.load(open(fn))
    res["R0"] = dict(rate=N, irreps=r0, genuine_resonances=[k for k, v in r0.items() if v["genuine_w1"] > 0 or v["genuine_w2"] > 0])
    main = L("main", N); sec = main["sectors"]
    w2 = pickle.load(open(wpath(f"way2_level{N}.pkl"), "rb"))
    agree_h = all((w2["sectors"][k]["leftnull_mp"] < 1e-8) == (sec[k]["residual_leftnull"] < 1e-8) for k in sec)
    agree_l = all((w2["sectors"][k].get("log_leftnull_mp", 0) < 1e-8) == (sec[k].get("log_residual_leftnull", 0) < 1e-8) for k in sec)
    res["way2"] = dict(w2, agree=bool(max(w2["coef_rel_diff"].values()) < 1e-8 and agree_h and agree_l and w2["fit_residual"] < 1e-10
                                       and all(v < 1e-8 for v in w2["unreached_sector_norms_way2"].values())))
    ctrl = {}
    for tag in ("ctrlA", "ctrlB"):
        runs = {n: L(tag, n) for n in range(2, N + 1)}
        ctrl[tag] = dict(lam1=runs[2]["lam1"], levels={n: dict(info=r["info"], solvable=_ok(r["sectors"]), sectors=r["sectors"]) for n, r in runs.items()})
    res["controls_gauge_modes"] = dict(runs=ctrl, pass_=all(v["levels"][n]["solvable"] for v in ctrl.values() for n in v["levels"]))
    gs = L("shift", N)["sectors"]
    res["control_gauge_shift"] = dict(shifted_level=N - 1, verdict_main=_ok(sec), verdict_shifted=_ok(gs), log_main=_logok(sec), log_shifted=_logok(gs),
                                      shifted_sectors=gs, pass_=bool(_ok(sec) == _ok(gs) and _logok(sec) == _logok(gs)))
    teeth = {k: min(r["random_source_residuals"]) for k, r in sec.items()}
    res["control_random_sources"] = dict(min_residual_per_sector=teeth, pass_=bool(all(v > 1e-6 for v in teeth.values())))
    res["levels"] = {n: dict(info=L("main", n)["info"], sectors=L("main", n)["sectors"]) for n in range(2, N + 1)}
    res["main_level"] = dict(sectors=sec, homogeneous_solvable=_ok(sec), log_solvable=_logok(sec), grey=_grey(sec),
                             two_ways_internal=all((r["residual_lstsq"] < 1e-8) == (r["residual_leftnull"] < 1e-8) for r in sec.values()))
    allp = (res["E0_homH_check"]["pass_"] and res["E0_validation"]["pass_"] and res["way2"]["agree"] and res["controls_gauge_modes"]["pass_"]
            and res["control_gauge_shift"]["pass_"] and res["control_random_sources"]["pass_"] and res["main_level"]["two_ways_internal"] and not _grey(sec)
            and main["info"]["fit_residual"] < 1e-10)
    res["all_checks_pass"] = bool(allp)
    allx = (allp or (not res["E0_validation"]["pass_"] and res["E0_validation"].get("pass_with_exact_reference", False) and all(
        x for x in (res["E0_homH_check"]["pass_"], res["way2"]["agree"], res["controls_gauge_modes"]["pass_"], res["control_gauge_shift"]["pass_"],
                    res["control_random_sources"]["pass_"], res["main_level"]["two_ways_internal"], not _grey(sec), main["info"]["fit_residual"] < 1e-10))))
    res["outcome_with_disclosed_deviation"] = ((f"SURVIVES_ORDER_{N}" if _ok(sec) else f"SURVIVES_WITH_LOG_{N}" if _logok(sec) else f"OBSTRUCTION_FOUND_AT_ORDER_{N}") if allx else "UNDETERMINED")
    res["outcome"] = ((f"SURVIVES_ORDER_{N}" if _ok(sec) else f"SURVIVES_WITH_LOG_{N}" if _logok(sec) else f"OBSTRUCTION_FOUND_AT_ORDER_{N}") if allp else "UNDETERMINED")
    json.dump(res, open(os.path.join(HERE, f"results137e_level{N}.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k].get('pass_', res[k].get('agree'))}" for k in ("E0_homH_check", "E0_validation", "way2", "controls_gauge_modes", "control_gauge_shift", "control_random_sources")]
    lines.append("R0 genuine rate-%d resonances among reached irreps: %s" % (N, res["R0"]["genuine_resonances"]))
    for k, r in sec.items():
        lines.append(f"  sector {k} cas={r['casimir']:.0f} ker/coker={r['kernel_dim']}/{r['cokernel_dim']} lstsq={r['residual_lstsq']:.2e} leftnull={r['residual_leftnull']:.2e}"
                     + (f" log={r['log_residual_lstsq']:.2e}/{r['log_residual_leftnull']:.2e}" if "log_residual_lstsq" in r else "")
                     + f" | way2 coefdiff={w2['coef_rel_diff'][k]:.1e} mp-leftnull={w2['sectors'][k]['leftnull_mp']:.2e}"
                     + (f" mp-log-leftnull={w2['sectors'][k]['log_leftnull_mp']:.2e}" if "log_leftnull_mp" in w2["sectors"][k] else ""))
    lines.append(f"E0 validation literal (vs doc 137c recorded, FD Hessian): max rel diff {res['E0_validation']['max_rel_diff']:.2e}; "
                 f"vs doc 137c code rerun with exact derivatives: {res['E0_validation'].get('max_rel_diff_exact_reference', float('nan')):.2e}")
    lines.append(f"outcome (literal pre-registered rule) {res['outcome']}")
    lines.append(f"outcome with the disclosed validation deviation {res['outcome_with_disclosed_deviation']}")
    open(os.path.join(HERE, f"log137e_level{N}.txt"), "w").write("\n".join(lines) + "\n")
    checkpoint(f"doc137e assemble level {N}: literal outcome {res['outcome']}; with disclosed deviation {res['outcome_with_disclosed_deviation']}")
    print("\n".join(lines))


if __name__ == "__main__":
    cmd = sys.argv[1]; a = sys.argv[2:]
    if cmd == "derivs": derivs()
    elif cmd == "e0": stage_e0(int(a[0]), int(a[1]))
    elif cmd == "irr": stage_irr(int(a[0]), int(a[1]))
    elif cmd == "r0": derivs(); stage_r0(int(a[0]), int(a[1]), int(a[2]))
    elif cmd == "level": stage_level(a[0], float(a[1]), int(a[2]), shift_level=int(a[3]) if len(a) > 3 else 0, seed=int(a[4]) if len(a) > 4 else 1)
    elif cmd == "way2": stage_way2(int(a[0]))
    elif cmd == "assemble": assemble(int(a[0]))
    elif cmd == "val137c": stage_val137c()
    elif cmd == "list": print(" ".join(f"{p},{q}" for p, q in cand_pqs(int(a[0]))))
