"""Doc 163 parts B and C (originator: Shawn Dykes): explicit-group irrep test of the 3-dim resonance kernel, and real versus
complex dimension of the 3 modes. Criteria: criteria163.json (commit 6b98502, pushed before this code). Free, local."""
import sys, os, json, time, math, pickle, itertools
os.environ.setdefault("WORK162", "/workspace/sam3-163-work")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc162")); sys.path.insert(0, os.path.join(HERE, "..", "doc162", "addendum1"))
import sectors162 as S
import explain162a1 as X
import numpy as np
from scipy.linalg import expm, logm, null_space
from scipy.optimize import brentq
PROG = "/workspace/sam3-163-progress.txt"; S.PROG = PROG; S.AL.PROG = PROG
AL, C, SE, G, nk = S.AL, S.C, S.SE, S.G, S.nk
E = G.ext
WORK = S.WORK
OUT = os.path.join(HERE, "resultsBC163.json")
br = lambda A, B: A @ B - B @ A


# ---------------- geometry: n in N(H)/H, fibre centraliser ----------------
def geometry():
    h, m = G.h, G.m
    rows = np.array([np.concatenate([br(h[i], h[k]).reshape(-1) for k in range(4)]) for i in range(4)]).T
    cz = null_space(rows); assert cz.shape[1] == 1
    Z = sum(ci * Hi for ci, Hi in zip(cz[:, 0].real, h))
    Ih = [br(h[i], h[j]) for i in range(4) for j in range(i + 1, 4)]
    B = m + h
    rows = np.array([np.concatenate([br(Bi, Xx).reshape(-1) for Xx in Ih]) for Bi in B]).T
    cc = null_space(rows)
    mproj = lambda Xx: sum(G.g(mi, Xx) * mi for mi in m)
    Y = [mproj(sum(ci * Bi for ci, Bi in zip(col.real, B))) for col in cc.T]; Y = [y for y in Y if np.linalg.norm(y) > 1e-8][0]
    W = br(Y, Z); W = W / math.sqrt(G.g(W, W))
    f = lambda t: G.g(W, expm(t * Y) @ Z @ expm(-t * Y))          # = -|Z| sin(kappa t)-type, simple zero at the inversion
    ts = np.linspace(0.05, 8, 400); vals = [f(t) for t in ts]
    roots = [brentq(f, ts[i], ts[i + 1], xtol=1e-15) for i in range(len(ts) - 1) if vals[i] * vals[i + 1] < 0]
    t = None
    for t0 in roots:
        n0 = expm(t0 * Y)
        if np.linalg.norm(n0 @ Z @ np.linalg.inv(n0) + Z) < 1e-10: t = t0; break
    n = expm(t * Y)
    hp = lambda Xx: sum(G.g(hi, Xx) * hi for hi in h)
    norm_h = max(np.linalg.norm(n @ Hi @ np.linalg.inv(n) - hp(n @ Hi @ np.linalg.inv(n))) for Hi in h)
    O = np.array([[G.g(m[a], n @ m[b] @ np.linalg.inv(n)) for b in range(6)] for a in range(6)])
    basis = []
    for i in range(6):
        for j in range(i + 1, 6):
            Eij = np.zeros((6, 6)); Eij[i, j] = 1; Eij[j, i] = -1; basis.append(Eij)
    rows = np.array([np.concatenate([(Eb @ Aa - Aa @ Eb).reshape(-1) for Aa in G.adh]) for Eb in basis]).T
    czf = null_space(rows); Cs = [sum(ci * Eb for ci, Eb in zip(col, basis)) for col in czf.T]
    return dict(Y=Y, t=t, n=n, O=O, Z=Z, norm_h=norm_h, inv_Z=float(np.linalg.norm(n @ Z @ np.linalg.inv(n) + Z)),
                O_orth=float(np.linalg.norm(O @ O.T - np.eye(6))), O_det=float(np.linalg.det(O)), Cs=Cs, cent_dim=len(Cs))


def lam(Om, k):
    """Lambda^k(Om) in the ext basis (minors)"""
    if k == 0: return np.ones((1, 1))
    idx = E.idx[k]; d = E.dim[k]; L = np.zeros((d, d), complex)
    for I, i in idx.items():
        for J, j in idx.items():
            L[i, j] = np.linalg.det(Om[np.ix_(I, J)])
    return L


# ---------------- representation-level maps (need the irrep basis S) ----------------
def factor_info(p, q):
    fs = SE.factors(p, q); kinds = []
    if p: kinds.append(("C4", p))
    if q: kinds.append(("V5", q))
    return fs, kinds


def kron_right(Y, mats, transpose=True):
    """Y (k x D) times (M_A (x) M_B)  ==  ((M_A^T (x) M_B^T) Y^T)^T"""
    dims = [M.shape[0] for M in mats]; k = Y.shape[0]
    if len(mats) == 1: return Y @ mats[0]
    T = Y.reshape(k, dims[0], dims[1])
    return np.einsum('kab,ai,bj->kij', T, mats[0], mats[1], optimize=True).reshape(k, -1)


def struct_c(rep, dim):
    """antilinear structure: c conj(rep(X)) = rep(X) c for all X in G.all; normalised unitary"""
    rows = []
    for Xx in G.all:
        Rx = rep(Xx); rows.append(np.kron(np.eye(dim), Rx) - np.kron(np.conj(Rx).T, np.eye(dim)))   # vec(Rx c - c conj(Rx)), column-major
    ns = null_space(np.vstack(rows)); assert ns.shape[1] == 1, ns.shape
    c = ns[:, 0].reshape(dim, dim, order="F"); c = c / np.sqrt(np.abs(np.linalg.det(c)) ** (2 / dim)) if abs(np.linalg.det(c)) > 0 else c
    u, s, vh = np.linalg.svd(c); c = c / s.mean()
    return c


def factor_group_mats(p, q, L4=None, c4=None, c5=None):
    """factor matrices of the group element exp(L4) (L4 in sp(2)) or of the structure maps"""
    out = []
    if p:
        f4 = nk.fock(4, p)[0]
        out.append(expm(f4(L4)) if L4 is not None else expm(f4(logm(c4))))
    if q:
        if L4 is not None: out.append(expm(nk.fock(5, q)[0](nk.V5(L4))))
        else: out.append(expm(nk.fock(5, q)[0](logm(c5))))
    return out


def sector_maps(p, q, b, Smat, v0, geo):
    """T_k(n), T_k(c) for fibre centraliser samples, sigma matrices; all on the Hom bases b[k]"""
    res = {}
    Sh = Smat.conj().T
    # n
    Fn = factor_group_mats(p, q, L4=geo["t"] * geo["Y"]); Fni = [np.linalg.inv(F) for F in Fn]
    def act_n(A, k): return lam(geo["O"], k) @ (kron_right(A @ Sh, Fni) @ Smat)
    # sigma
    c4 = struct_c(lambda Xx: Xx, 4); c5 = struct_c(nk.V5, 5)
    Cf = factor_group_mats(p, q, c4=c4, c5=c5)
    JW = kron_right(Sh, [np.conj(F) for F in Cf]).conj() if False else None
    # J_W = S^H Cf conj(S)  (W coords).  Checks via vectors:
    def Japply(v):  # v in W coords -> J v = J_W conj(v)
        vk = np.conj(Smat @ v); dims = [F.shape[0] for F in Cf]
        if len(Cf) == 1: wk = Cf[0] @ vk
        else: wk = np.einsum('ai,bj,ij->ab', Cf[0], Cf[1], vk.reshape(dims)).reshape(-1)
        return Sh @ wk, wk
    jv0, wk = Japply(v0); theta = complex(np.vdot(v0, jv0))
    leakW = float(np.linalg.norm(wk - Smat @ (Sh @ wk)))
    jjv0, _ = Japply(jv0); JJ = complex(np.vdot(v0, jjv0))
    rng = np.random.default_rng(11); rv = rng.normal(size=Smat.shape[1]) + 1j * rng.normal(size=Smat.shape[1]); rv /= np.linalg.norm(rv)
    jjr, _ = Japply(Japply(rv)[0]); JJr = float(np.linalg.norm(jjr - rv)), float(np.linalg.norm(jjr + rv))
    def sigma(A):   # e^{i theta} conj(A J_W),  A J_W = (A S^H) Cf conj(S)
        return theta * np.conj(kron_right(A @ Sh, Cf) @ np.conj(Smat))
    c4sq = float(np.linalg.norm(c4 @ np.conj(c4) + np.eye(4))); c5sq = float(np.linalg.norm(c5 @ np.conj(c5) - np.eye(5)))
    res.update(theta=[theta.real, theta.imag], theta_abs=abs(theta), JJ_v0=[JJ.real, JJ.imag], JJ_random_plus_minus=JJr, J_leak_out_of_W=leakW,
               c4_squares_to_minus1=c4sq, c5_squares_to_plus1=c5sq)
    rng = np.random.default_rng(5); cs = [np.eye(6)] + [expm(sum(a * Cc for a, Cc in zip(rng.uniform(-math.pi, math.pi, len(geo["Cs"])), geo["Cs"]))) for _ in range(12)]
    T = {"n": {}, "sigma": {}, **{f"c{i}": {} for i in range(len(cs))}}; leaks = {}
    for k in range(6):
        if not b[k]: continue
        Bk = b[k]
        def coords(fun):
            imgs = [fun(A) for A in Bk]; Tm = np.array([[np.sum(np.conj(Bi) * Im) for Im in imgs] for Bi in Bk])
            lk = max(np.linalg.norm(Im - sum(Tm[i, j] * Bk[i] for i in range(len(Bk)))) for j, Im in enumerate(imgs)); return Tm, float(lk)
        T["n"][k], leaks[f"n{k}"] = coords(lambda A: act_n(A, k))
        T["sigma"][k], leaks[f"sigma{k}"] = coords(sigma)
        for i, cc in enumerate(cs):
            Lc = lam(cc, k); T[f"c{i}"][k], leaks[f"c{i}_{k}"] = coords(lambda A: Lc @ A)
    res["leaks"] = leaks; res["T"] = T; res["n_cs"] = len(cs)
    return res


# ---------------- pencil-level ----------------
def blocks(Tk, ks):
    from scipy.linalg import block_diag
    return block_diag(*[Tk[k] for k in ks])


def genuine(op, root):
    D3, D4, Tp, M = AL.pencil(op); K, _ = X.nullsp(M(root)); Lx = X.gauge_Lx(op, root)
    U, s, _ = np.linalg.svd(Lx, full_matrices=False); gr = int((s > 1e-8 * max(1, s.max())).sum()); Gm = U[:, :gr]
    Kp = K - Gm @ (Gm.conj().T @ K); Uq, _, _ = np.linalg.svd(Kp, full_matrices=False); Qb = Uq[:, :K.shape[1] - gr]
    return M, Qb, Gm


def detector(M0, M1, Qb, Gm, elems, tol=1e-8):
    """elems: list of (name, Pc, Pr). Explicit-group irrep test."""
    nM = max(np.linalg.norm(M0), np.linalg.norm(M1))
    Z = np.hstack([Qb, Gm]) if Gm.shape[1] else Qb; Qz, _ = np.linalg.qr(Z)
    passing, info = [], []
    for name, Pc, Pr in elems:
        r0 = float(np.linalg.norm(Pr @ M0 - M0 @ Pc) / nM); r1 = float(np.linalg.norm(Pr @ M1 - M1 @ Pc) / nM)
        ok = r0 < tol and r1 < tol; ent = dict(name=name, res0=r0, res1=r1, passes=ok)
        if ok:
            PQ = Pc @ Qb; leak = float(np.linalg.norm(PQ - Qz @ (Qz.conj().T @ PQ))); RQ = Qb.conj().T @ PQ
            ent.update(leak=leak, eig=[[complex(z).real, complex(z).imag] for z in np.linalg.eigvals(RQ)])
            if leak < tol: passing.append(RQ)
        info.append(ent)
    e = Qb.shape[1]
    nonscalar = [R for R in passing if np.linalg.norm(R - np.trace(R) / e * np.eye(e)) > 1e-8]
    if not nonscalar: return dict(outcome="NO_SYMMETRY", n_passing=len(passing), elements=info)
    rows = [np.kron(np.eye(e), R) - np.kron(R.T, np.eye(e)) for R in passing]
    cdim = null_space(np.vstack(rows), rcond=1e-9).shape[1]
    return dict(outcome="MULTIPLET_%d" % e if cdim == 1 else "SPLIT", schur_commutant_dim=int(cdim), n_passing=len(passing), elements=info)


def rand_so3(rng):
    A = rng.normal(size=(3, 3)); Q, R = np.linalg.qr(A); Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0: Q[:, 0] *= -1
    return Q


def planted_B():
    rng = np.random.default_rng(7); out = {}
    def crand(*sh): return rng.normal(size=sh) + 1j * rng.normal(size=sh)
    # ctrl 1 and 3: I3 (x) small pencil with a 1-dim kernel at 13 and 1-dim constant gauge
    ns, g = 6, 1
    U = crand(ns, ns); V = crand(ns, ns)
    D0 = np.diag([-13.0] + [1.0] * (ns - 1)).astype(complex); D1 = np.diag([1.0] + [0.0] * (ns - 1)).astype(complex)
    s0 = np.hstack([U @ D0 @ V, np.zeros((ns, g))]); s1 = np.hstack([U @ D1 @ V, np.zeros((ns, g))])
    M0 = np.kron(np.eye(3), s0); M1 = np.kron(np.eye(3), s1); n = M0.shape[1]
    K, _ = X.nullsp(M0 + 13 * M1); Gm = np.zeros((n, 3), complex)
    for c in range(3): Gm[c * (ns + g) + ns, c] = 1
    Kp = K - Gm @ (Gm.conj().T @ K); Qb = np.linalg.svd(Kp, full_matrices=False)[0][:, :3]
    so3 = [rand_so3(rng) for _ in range(6)]
    el = [(f"R{i}", np.kron(R, np.eye(ns + g)), np.kron(R, np.eye(ns))) for i, R in enumerate(so3)]
    out["ctrl1_symmetric_SO3"] = detector(M0, M1, Qb, Gm, el)
    P3 = np.roll(np.eye(3), 1, axis=0)
    out["ctrl3_Z3_only"] = detector(M0, M1, Qb, Gm, [("Z3", np.kron(P3, np.eye(ns + g)), np.kron(P3, np.eye(ns))), ("Z3^2", np.kron(P3 @ P3, np.eye(ns + g)), np.kron(P3 @ P3, np.eye(ns)))])
    # ctrl 2: generic pencil, semisimple rank-3 drop at 13, same-shaped SO(3) candidates
    nn = 18; Aa = crand(nn, nn); u_, s_, vh_ = np.linalg.svd(Aa); s_[-3:] = 0; Aa = (u_ * s_) @ vh_; Bb = crand(nn, nn)
    N0 = np.hstack([Aa - 13 * Bb, np.zeros((nn, 3))]); N1 = np.hstack([Bb, np.zeros((nn, 3))]); n2 = N0.shape[1]
    K2, _ = X.nullsp(N0 + 13 * N1); G2 = np.zeros((n2, 3), complex); G2[nn:, :] = np.eye(3)
    Kp2 = K2 - G2 @ (G2.conj().T @ K2); Q2 = np.linalg.svd(Kp2, full_matrices=False)[0][:, :3]
    el2 = [(f"R{i}", np.kron(R, np.eye(n2 // 3)), np.kron(R, np.eye(nn // 3))) for i, R in enumerate(so3)]
    out["ctrl2_generic_no_symmetry"] = detector(N0, N1, Q2, G2, el2)
    out["pass"] = (out["ctrl1_symmetric_SO3"]["outcome"] == "MULTIPLET_3" and out["ctrl2_generic_no_symmetry"]["outcome"] == "NO_SYMMETRY"
                   and out["ctrl3_Z3_only"]["outcome"] == "SPLIT")
    return out


def analyse_sector(p, q, root, b, d, inv, swap, Smat, geo, tag):
    op = dict(pq=(p, q), b=b, d=d, dim=Smat.shape[1], swap=swap, cas=None)
    M, Qb, Gm = genuine(op, root); M0 = M(0.0); M1 = M(1.0) - M0
    v0 = inv[:, 0]
    mp = sector_maps(p, q, b, Smat, v0, geo); T = mp["T"]
    cols, rows = [2, 3], [3, 4, 4, 5]
    els = [("n", blocks(T["n"], cols), blocks(T["n"], rows))]
    for i in range(mp["n_cs"]):
        Tc = T[f"c{i}"]; els.append((f"c{i}", blocks(Tc, cols), blocks(Tc, rows)))
        Tnc = {k: T["n"][k] @ Tc[k] for k in Tc}; els.append((f"n*c{i}", blocks(Tnc, cols), blocks(Tnc, rows)))
    det = detector(M0, M1, Qb, Gm, els)
    # part C: sigma
    Sc, Sr = blocks(T["sigma"], cols), blocks(T["sigma"], rows)
    compat = [float(np.linalg.norm(Mi @ Sc - Sr @ np.conj(Mi)) / np.linalg.norm(Mi)) for Mi in (M0, M1)]
    SQ = Qb.conj().T @ Sc @ np.conj(Qb); leakQ = float(np.linalg.norm(Sc @ np.conj(Qb) - Qb @ SQ))
    invol = float(np.linalg.norm(SQ @ np.conj(SQ) - np.eye(Qb.shape[1])))
    # real dim, way 1: fixed space of c -> SQ conj(c) (real-linear on R^{2e}); way 2: real rank of {x + sigma x, i(x - sigma x)}
    e = Qb.shape[1]
    def realmat(Aa):  # real-linear map c -> Aa conj(c) on R^{2e}
        return np.block([[Aa.real, Aa.imag], [Aa.imag, -Aa.real]])
    Lr = realmat(SQ); fix1 = int(np.sum(np.abs(np.linalg.eigvals(Lr) - 1) < 1e-6))
    vecs = []
    for i in range(e):
        for z in (Qb[:, i], 1j * Qb[:, i]):
            sz = Sc @ np.conj(z); vecs.append(np.concatenate([(z + sz).real, (z + sz).imag]))
    rk2 = int(np.linalg.matrix_rank(np.array(vecs).T, tol=1e-8))
    partC = dict(sigma_pencil_compat=compat, leak_sigma_Q=leakQ, SQ_involution_residual=invol, real_dim_way1=fix1, real_dim_way2=rk2,
                 theta_abs=mp["theta_abs"], JJ_v0=mp["JJ_v0"], JJ_random_plus_minus=mp["JJ_random_plus_minus"], J_leak_out_of_W=mp["J_leak_out_of_W"],
                 c4_squares_to_minus1=mp["c4_squares_to_minus1"], c5_squares_to_plus1=mp["c5_squares_to_plus1"])
    ok = (max(compat) < 1e-8 and leakQ < 1e-8 and invol < 1e-8 and abs(mp["theta_abs"] - 1) < 1e-8 and mp["J_leak_out_of_W"] < 1e-8)
    partC["outcome"] = ("UNDETERMINED" if not ok else ("ALL_%d_REAL" % e if fix1 == e == rk2 else f"FEWER_REAL({min(fix1, rk2)})"))
    out = dict(pq=[p, q], root=root, genuine_dim=e, partB=det, partC=partC, hom_leaks_max=max(mp["leaks"].values()),
               leaks={k: v for k, v in mp["leaks"].items() if v > 1e-8})
    S.checkpoint(f"doc163 BC {tag} ({p},{q}) at {root:.4f}: genuine={e} B={det['outcome']} passing={det['n_passing']} "
                 f"n_res={[ (x['res0'], x['res1']) for x in det['elements'] if x['name']=='n']} C={partC['outcome']} realdim={fix1}/{rk2} "
                 f"compat={max(compat):.1e} leakQ={leakQ:.1e} homleak={out['hom_leaks_max']:.1e}")
    return out


def build_with_S(p, q):
    """as sectors162.build_lean, but keeps S; returns V, S, N, swap"""
    from scipy.sparse.linalg import expm_multiply
    fs = SE.factors(p, q); kr = SE.KronRep(fs); D = kr.D; dW = S.weyl_dim(p, q)
    hws = [SE._hw_of(r, dd) for r, dd in fs]
    hw = hws[0][0] if len(hws) == 1 else np.kron(hws[0][0], hws[1][0])
    Sm = np.zeros((D, dW), complex); Sm[:, 0] = hw / np.linalg.norm(hw); nn = 1; fr = Sm[:, :1].copy()
    while fr.shape[1]:
        S.guard(f"bc build {p},{q}")
        Yy = np.hstack([kr.apply(Xx, fr) for Xx in G.all]); fr, _, _ = S._orth_new(Yy, Sm, nn); del Yy
        mm = fr.shape[1]
        if nn + mm > dW: raise RuntimeError("overflow")
        Sm[:, nn:nn + mm] = fr; nn += mm
    assert nn == dW
    mats = []
    for Xx in G.all:
        Mx = np.zeros((dW, dW), complex)
        for c0 in range(0, dW, 192): Mx[:, c0:c0 + 192] = Sm.conj().T @ kr.apply(Xx, Sm[:, c0:c0 + 192])
        mats.append(Mx)
    f = lambda Xx: sum(c * M_ for c, M_ in zip(S.coeffs(Xx), mats))
    V = {"m": mats[:6], "h": mats[6:], "dim": dW, "f": f}
    Hs = sum(f(Xx).conj().T @ f(Xx) for Xx in S.R.CS); Hs = (Hs + Hs.conj().T) / 2
    w, U = np.linalg.eigh(Hs); N = U[:, w < 1e-8 * max(1.0, w.max())]
    wN = expm_multiply(np.pi / 2 * f(S.R.OMS), N); ev = np.linalg.eigvals(N.conj().T @ wN)
    swap = (int(N.shape[1]), int(np.sum(np.abs(ev - 1) < 1e-6)))
    return V, Sm, N, swap


def main(cmd, *a):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    geo = geometry()
    res["geometry"] = dict(t=geo["t"], norm_h=geo["norm_h"], inv_Z=geo["inv_Z"], O_orth=geo["O_orth"], O_det=geo["O_det"], centraliser_dim=geo["cent_dim"])
    if cmd == "controls":
        res["planted"] = planted_B(); S.checkpoint(f"doc163 B planted controls pass={res['planted']['pass']} " + str({k: v['outcome'] for k, v in res['planted'].items() if k != 'pass'}))
    elif cmd == "small":   # control sectors with saved S
        res.setdefault("sectors", {})
        for (p, q), root in (((0, 2), 1.0), ((4, 2), None)):
            rec = pickle.load(open(f"/workspace/sam3-137e-work/irr_{p}_{q}.pkl", "rb"))
            rt = root if root is not None else (-7 + math.sqrt(1 + 4 * S.casimir(p, q))) / 2
            res["sectors"][str((p, q))] = analyse_sector(p, q, rt, rec["b"], rec["d"], rec["inv"], rec["swap"], rec["S"], geo, "control")
    elif cmd == "big":
        p, q, root = int(a[0]), int(a[1]), float(a[2])
        res = json.load(open(OUT)) if os.path.exists(OUT) else res
        t = time.time(); V, Sm, N, swap = build_with_S(p, q); b, d = C.link_ops_hw(V); del V["m"], V["h"]
        out = analyse_sector(p, q, root, b, d, N, swap, Sm, geo, "main")
        out["build_s"] = time.time() - t
        res = json.load(open(OUT)) if os.path.exists(OUT) else res
        res.setdefault("sectors", {})[str((p, q))] = out
    json.dump(res, open(OUT, "w"), indent=1, default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])


def diag_d(p, q):
    """diagnostic: does the n-action commute with the link differentials d (it must, if the action is right)?"""
    geo = geometry(); rec = pickle.load(open(f"/workspace/sam3-137e-work/irr_{p}_{q}.pkl", "rb"))
    mp = sector_maps(p, q, rec["b"], rec["S"], rec["inv"][:, 0], geo); T = mp["T"]["n"]; d = rec["d"]
    return {k: float(np.linalg.norm(T[k + 1] @ d[k] - d[k] @ T[k]) / max(np.linalg.norm(d[k]), 1e-300)) for k in range(5) if d[k].size}
