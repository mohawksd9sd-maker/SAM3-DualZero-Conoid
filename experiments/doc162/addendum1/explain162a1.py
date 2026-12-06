"""Doc 162 addendum 1 - why is the excess 3? Candidates E1-E7 per criteria162a1.json (pushed before this code, commit ff723c3).
POST-HOC; does not change doc 162's verdict. Originator: Shawn Dykes. Free, light."""
import sys, os, json, math, time, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
import sectors162 as S
import numpy as np
AL, C, R, S2, SE, G, nk = S.AL, S.C, S.R, S.S2, S.SE, S.G, S.nk
W162, W137 = S.WORK, "/workspace/sam3-137e-work"
OUT = os.path.join(HERE, "results162a1.json")
cp = S.checkpoint
SH = 0.37


def op_of(p, q):
    for w in (W162, W137):
        fn = os.path.join(w, f"irr_{p}_{q}.pkl")
        if os.path.exists(fn):
            rec = pickle.load(open(fn, "rb"))
            if "b" not in rec: return None
            return dict(pq=(p, q), b=rec["b"], d=rec["d"], cas=rec["cas"], dim=rec["dim"], swap=rec["swap"], inv=rec["inv"])
    return None


_MP = {}
def pencil_mp(op):
    D1m = S.d1_mpmath(); b, d = op["b"], op["d"]; n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    Tp = C.theta_prime_hom(b, D1m)
    D3 = lambda lam: S2.d_cone(d, 3, lam, n2, n3); D4 = lambda lam: S2.d_cone(d, 4, lam, n3, n4)
    return D3, D4, Tp, (lambda lam: np.vstack([D3(lam), D4(lam) @ Tp]))


def roots_of(op):
    cas = S.casimir(*op["pq"]); return [(-7 + s * math.sqrt(1 + 4 * cas)) / 2 for s in (1, -1)]


def nullsp(M, tol=1e-9):
    U, s, Vh = np.linalg.svd(M); r = int((s > tol * s.max()).sum()); return Vh[r:].conj().T, s


def gauge_Lx(op, lam):
    b, d = op["b"], op["d"]; n0, n1, n2 = len(b[0]), len(b[1]), len(b[2])
    Wom = R.coords(b[0], b[2], lambda Am: R.W_OM @ Am) if n0 and n2 else np.zeros((n2, n0))
    Ire = R.coords(b[1], b[2], lambda Am: R.I_RE @ Am) if n1 and n2 else np.zeros((n2, n1))
    Iom = R.coords(b[1], b[1], lambda Am: R.I_OM @ Am) if n1 else np.zeros((n1, n1))
    zeta = np.hstack([-Wom, Ire]); tau = np.hstack([np.zeros((n1, n0)), Iom])
    return np.vstack([(lam + 3) * zeta - d[1] @ tau, d[2] @ zeta])


def rank_gap(s):
    """doc 146 gap rule on a singular value list (descending): (rank, grey)"""
    if len(s) == 0 or s[0] == 0: return 0, False
    r = np.asarray(s) / s[0]; return int((r > 1e-6).sum()), bool(((r >= 1e-9) & (r <= 1e-6)).any())


def mp_svals(Mx, dps=30):
    import mpmath as mp
    mp.mp.dps = dps
    A_ = mp.matrix([[mp.mpc(complex(z)) for z in row] for row in Mx])
    return sorted([float(abs(x)) for x in mp.svd_c(A_, compute_uv=False)], reverse=True)


# ---------------- E2 / E6 detectors on a generic affine pencil ----------------
def commutant_algebra(M0, M1, Qb, Gm):
    """restrictions to Q = K/Gauge of the commutant {(P,Qm): Qm M_i = M_i P}; returns dict"""
    m, n = M0.shape
    I_n, I_m = np.eye(n), np.eye(m)
    # vec column-major: vec(Qm M) = (M^T (x) I_m) vec(Qm); vec(M P) = (I_n (x) M) vec(P)
    rows = []
    for Mi in (M0, M1):
        rows.append(np.hstack([-np.kron(I_n, Mi), np.kron(Mi.T, I_m)]))
    Big = np.vstack(rows)
    U, s, Vh = np.linalg.svd(Big, full_matrices=True)
    r = int((s > 1e-9 * s.max()).sum()); Nsp = Vh[r:].conj().T      # columns: [vec P ; vec Q]
    k = Qb.shape[1]
    Pmat = lambda v: v[:n * n].reshape(n, n, order="F")
    Z = np.hstack([Qb, Gm]) if Gm.shape[1] else Qb
    Qz, _ = np.linalg.qr(Z)
    res, leak = [], 0.0
    for j in range(Nsp.shape[1]):
        P = Pmat(Nsp[:, j]); PQ = P @ Qb
        leak = max(leak, float(np.linalg.norm(PQ - Qz @ (Qz.conj().T @ PQ))))
        res.append(Qb.conj().T @ PQ)
    res = np.array(res)
    if len(res) == 0: return dict(commutant_dim=0, algebra_dim=0, commutative=True, leak=0.0)
    flat = res.reshape(len(res), -1); sv = np.linalg.svd(flat, compute_uv=False)
    adim = int((sv > 1e-8 * max(sv.max(), 1e-300)).sum()) if sv.max() > 1e-12 else 0
    comm = 0.0
    idx = np.random.default_rng(0).choice(len(res), size=min(len(res), 60), replace=False)
    for i in idx:
        for j in idx[:20]: comm = max(comm, float(np.abs(res[i] @ res[j] - res[j] @ res[i]).max()))
    # does the span contain non-scalars?  dimension of span modulo identity
    nonscalar = bool(adim >= 2)
    outc = "NONE" if adim <= 1 else ("NONABELIAN" if (comm > 1e-8 or adim >= 4) else "ABELIAN_SPLIT")
    return dict(commutant_dim=int(Nsp.shape[1]), algebra_dim=adim, max_commutator=comm, leak=leak, outcome=outc)


def slopes(Mfun, root, g, e, mpmode=False, epss=(1e-2, 1e-3, 1e-4)):
    vals = []
    for eps in epss:
        Mx = Mfun(root + eps)
        s = np.array(mp_svals(Mx)) if mpmode else np.linalg.svd(Mx, compute_uv=False)
        s = np.concatenate([s, np.zeros(max(0, Mx.shape[1] - len(s)))]); sa = np.sort(s)  # ascending, padded to n columns
        vals.append(sa[g:g + e] / sa[-1])
    vals = np.array(vals)
    ex = [float(np.log10(vals[1][i] / vals[2][i])) for i in range(e)]
    cls = "SEMISIMPLE_TRIPLE" if all(abs(x - 1) < 0.15 for x in ex) else ("JORDAN_LINKED" if any(x > 1.85 for x in ex) else "UNCLASSIFIED")
    return dict(values=vals.tolist(), exponents=ex, outcome=cls)


# ---------------- planted controls ----------------
def planted(kind, seed=1):
    rng = np.random.default_rng(seed); r13 = 13.0
    def crand(*sh): return rng.normal(size=sh) + 1j * rng.normal(size=sh)
    g = 4
    if kind == "A":     # I3 (x) generic small pencil with a 1-dim kernel at 13
        ns = 7; U = crand(ns, ns); Vv = crand(ns, ns)
        D0 = np.diag([-r13] + [1.0] * (ns - 1)).astype(complex); D1 = np.diag([1.0] + [0.0] * (ns - 1)).astype(complex)
        Ms0 = U @ D0 @ Vv; Ms1 = U @ D1 @ Vv
        Ms0 = np.hstack([Ms0, np.zeros((ns, g))]); Ms1 = np.hstack([Ms1, np.zeros((ns, g))])
        M0 = np.kron(np.eye(3), Ms0); M1 = np.kron(np.eye(3), Ms1)
    elif kind == "B":   # generic non-symmetric affine pencil, rank drop 3 at 13
        n = 12; Aa = crand(n, n); U_, s_, Vh_ = np.linalg.svd(Aa); s_[-3:] = 0; Aa = (U_ * s_) @ Vh_
        Bb = crand(n, n); M0 = Aa - r13 * Bb; M1 = Bb
        M0 = np.hstack([M0, np.zeros((n, g))]); M1 = np.hstack([M1, np.zeros((n, g))])
    else:               # C: Jordan blocks 2,2,1 at 13
        n = 5; N = np.zeros((n, n)); N[0, 1] = 1; N[2, 3] = 1
        U = crand(n, n); Vv = crand(n, n)
        M0 = U @ (N - r13 * np.eye(n)) @ Vv; M1 = U @ Vv
        M0 = np.hstack([M0, np.zeros((n, g))]); M1 = np.hstack([M1, np.zeros((n, g))])
    n = M0.shape[1]; Mf = lambda lam: M0 + lam * M1
    mult = 3 if kind == "A" else 1; g = g * mult
    K, _ = nullsp(Mf(r13)); Gm = np.zeros((n, g), complex)
    if kind == "A":
        gs = 4; ns = n // 3
        for c in range(3): Gm[c * ns + ns - gs: c * ns + ns, c * gs:(c + 1) * gs] = np.eye(gs)
    else: Gm[n - g:, :] = np.eye(g)
    Kp = K - Gm @ (Gm.conj().T @ K)
    Qb = np.linalg.qr(np.linalg.svd(Kp, full_matrices=False)[0][:, : K.shape[1] - g])[0]
    return M0, M1, Mf, Qb, Gm, g


def controls():
    out = {}
    for kind in "ABC":
        M0, M1, Mf, Qb, Gm, g = planted(kind)
        e = Qb.shape[1]
        out[kind] = dict(genuine_dim=e, E2=commutant_algebra(M0, M1, Qb, Gm), E6=slopes(Mf, 13.0, g, e))
    out["pass"] = (out["A"]["E2"]["outcome"] == "NONABELIAN" and out["A"]["E6"]["outcome"] == "SEMISIMPLE_TRIPLE"
                   and out["B"]["E2"]["outcome"] == "NONE" and out["B"]["E6"]["outcome"] == "SEMISIMPLE_TRIPLE"
                   and out["C"]["E6"]["outcome"] == "JORDAN_LINKED")
    return out


# ---------------- per-sector analysis (E1, E2, E3, E5, E6, E7 way 1) ----------------
def labels_blocks(op):
    """(q, h-Casimir) label for each of the n2 + n3 basis elements (b[2], b[3])"""
    labs = []
    for k in (2, 3):
        Zq = -1j * sum(c * D.astype(complex) for c, D in zip(C.HZ, G.Dh[k]))
        CL = -sum(D.astype(complex) @ D.astype(complex) for D in G.Dh[k])
        for A_ in op["b"][k]:
            nm = np.sum(A_.conj() * A_).real
            q = np.sum(A_.conj() * (Zq @ A_)).real / nm; c = np.sum(A_.conj() * (CL @ A_)).real / nm
            labs.append((round(float(q), 4), round(float(c), 4)))
    return labs


def analyse(p, q, root):
    op = op_of(p, q); D3, D4, Tp, M = AL.pencil(op); _, _, _, Mmp = pencil_mp(op)
    n2, n3 = len(op["b"][2]), len(op["b"][3]); n = n2 + n3
    r = {}
    # E1: singular values, both ways
    s1 = np.linalg.svd(M(root), compute_uv=False); s2 = np.array(mp_svals(M(root)))
    def gapinfo(s):
        sa = np.sort(s)
        ker = int((sa / sa[-1] < 1e-9).sum()); kk = ker
        return dict(kernel=ker, kth_largest_zero=float(sa[kk - 1] / sa[-1]), next=float(sa[kk] / sa[-1]), gap=float(sa[kk] / max(sa[kk - 1], 1e-300)))
    r["E1"] = dict(way1=gapinfo(s1), way2=gapinfo(s2))
    # (registered wording: kernel 10 = 7 gauge + 3; for the excess-1 controls the same rule reads kernel = gauge rank + genuine dim, set below)
    # genuine space
    K, _ = nullsp(M(root)); Lx = gauge_Lx(op, root); Gu = np.linalg.svd(Lx, full_matrices=False)
    gr = int((Gu[1] > 1e-8 * max(1, Gu[1].max())).sum()); Gm = Gu[0][:, :gr]
    Kp = K - Gm @ (Gm.conj().T @ K); Uq, sq, _ = np.linalg.svd(Kp, full_matrices=False); Qb = Uq[:, : K.shape[1] - gr]
    e = Qb.shape[1]
    r["E1"]["outcome"] = ("RULED_OUT" if (r["E1"]["way1"]["kernel"] == r["E1"]["way2"]["kernel"] == gr + e and r["E1"]["way1"]["gap"] >= 1e6 and r["E1"]["way2"]["gap"] >= 1e6)
                          else "CONFIRMED_OR_UNDETERMINED")
    r["genuine_dim"] = int(e); r["gauge_rank"] = gr; r["kernel"] = int(K.shape[1])
    # teeth: genuine space at root + 0.37
    K2, _ = nullsp(M(root + SH)); r["teeth_kernel_at_shift"] = int(K2.shape[1])
    # E2
    M0 = M(0.0); M1 = M(1.0) - M0
    r["E2"] = commutant_algebra(M0, M1, Qb, Gm)
    # E3
    labs = labels_blocks(op); Proj = Qb @ Qb.conj().T; w = np.real(np.diag(Proj))
    blocks = {}
    for l, wi in zip(labs, w): blocks.setdefault(l, [0.0, 0]); blocks[l][0] += float(wi); blocks[l][1] += 1
    tot = float(w.sum()); top = max(blocks.items(), key=lambda kv: kv[1][0])
    r["E3"] = dict(blocks={str(k): v for k, v in sorted(blocks.items())}, top_block=str(top[0]), top_weight_frac=top[1][0] / tot, top_block_dim=top[1][1],
                   n_blocks_with_weight=int(sum(1 for v in blocks.values() if v[0] / tot > 1e-6)),
                   outcome="CONFIRMED" if (top[1][0] / tot >= 1 - 1e-6 and top[1][1] >= 3) else "RULED_OUT" if top[1][0] / tot < 1 - 1e-6 else "UNDETERMINED")
    # E5
    kd = lambda Mx: Mx.shape[1] - rank_gap(np.linalg.svd(Mx, compute_uv=False))[0]
    r["E5"] = {}
    for nm, F in (("D3", D3), ("D4Theta", lambda lam: D4(lam) @ Tp), ("M", M)):
        a, b_ = kd(F(root)), kd(F(root + SH)); r["E5"][nm] = dict(at_root=a, at_shift=b_, jump=a - b_)
    r["E5"]["outcome"] = ("D3_JUMPS" if r["E5"]["D3"]["jump"] else "THETA_ONLY" if r["E5"]["D4Theta"]["jump"] and not r["E5"]["D3"]["jump"] else "INTERSECTION_ONLY")
    # E6
    g = gr
    r["E6"] = dict(way1=slopes(M, root, g, e), way2=slopes(Mmp, root, g, e, mpmode=True))
    # E7 way 1: base-point values of the genuine modes and of the gauge modes
    v0 = op["inv"][:, 0]; b2, b3 = op["b"][2], op["b"][3]
    def base(x):
        A2 = sum(x[i] * b2[i] for i in range(n2)); A3 = sum(x[n2 + j] * b3[j] for j in range(n3))
        return np.concatenate([A2 @ v0, A3 @ v0])
    Vq = np.array([base(Qb[:, i]) for i in range(e)]).T; Vg = np.array([base(Gm[:, i]) for i in range(gr)]).T
    rk = lambda X: int((np.linalg.svd(X, compute_uv=False) > 1e-8 * max(1, np.linalg.svd(X, compute_uv=False).max())).sum()) if X.size else 0
    r["E7_way1"] = dict(N_dim=int(op["inv"].shape[1]), swap=list(op["swap"]), base_rank_genuine=rk(Vq), base_rank_gauge=rk(Vg), base_rank_joint=rk(np.hstack([Vq, Vg])),
                        hom_rank_genuine=int(np.linalg.matrix_rank(Qb, tol=1e-8)),
                        S_inv=int(e * op["inv"].shape[1]), S_even=int(e * op["swap"][1]))
    return r


# ---------------- E4 table ----------------
def e4_row(p, q, mpmode=True):
    op = op_of(p, q)
    if op is None: return None
    D3, D4, Tp, M = AL.pencil(op); _, _, _, Mmp = pencil_mp(op) if mpmode else (None,) * 4
    Lx = gauge_Lx(op, 0.5); grk = int((np.linalg.svd(Lx, compute_uv=False) > 1e-8).sum())
    row = dict(pq=[p, q], dim=op["dim"], gauge_rank=grk, roots=[], swap=list(op["swap"]))
    for rt in roots_of(op):
        a, ga = (lambda s: (M(rt).shape[1] - rank_gap(s)[0], rank_gap(s)[1]))(np.linalg.svd(M(rt), compute_uv=False))
        b_, gb = (lambda s: (M(rt + SH).shape[1] - rank_gap(s)[0], rank_gap(s)[1]))(np.linalg.svd(M(rt + SH), compute_uv=False))
        ent = dict(root=rt, excess1=int(a - b_), kernel_at_shift=int(b_), grey1=bool(ga or gb))
        if mpmode:
            sa = mp_svals(Mmp(rt)); sb = mp_svals(Mmp(rt + SH)); ra, gra = rank_gap(sa); rb, grb = rank_gap(sb)
            ent.update(excess2=int((M(rt).shape[1] - ra) - (M(rt + SH).shape[1] - rb)), grey2=bool(gra or grb))
        row["roots"].append(ent)
    return row


def e4_all(mpmode=True):
    rows = []; sectors = []
    for fn in sorted(os.listdir(W137)):
        if fn.startswith("irr_") and fn.endswith(".pkl"):
            p, q = map(int, fn[4:-4].split("_")); sectors.append((p, q))
    sectors += [pq for pq in S.SECTORS]
    for p, q in sorted(set(sectors)):
        if p % 2: continue
        t = time.time(); r = e4_row(p, q, mpmode)
        if r is None: continue
        rows.append(r); cp(f"a1 E4 ({p},{q}): " + "; ".join(f"root {x['root']:.4f} e1={x['excess1']} e2={x.get('excess2')}" for x in r["roots"]) + f" gauge={r['gauge_rank']} ({time.time()-t:.0f}s)")
    return rows


# ---------------- E7 way 2: theorem control on small sectors ----------------
def e7_way2(pqs=((0, 4), (2, 2), (4, 2))):
    from scipy.linalg import expm
    out = {}; rng = np.random.default_rng(3)
    for p, q in pqs:
        mats = S.build_lean(p, q); dW = S.weyl_dim(p, q)
        f = lambda X: sum(c * M_ for c, M_ in zip(S.coeffs(X), mats))
        V = {"m": mats[:6], "h": mats[6:], "dim": dW, "f": f}
        Hs = sum(f(X).conj().T @ f(X) for X in R.CS); Hs = (Hs + Hs.conj().T) / 2
        w, U = np.linalg.eigh(Hs); N = U[:, w < 1e-8 * max(1.0, w.max())]
        if not N.shape[1]: out[str((p, q))] = dict(note="no U(2)-invariant"); continue
        v0 = N[:, 0]; b, d = C.link_ops_hw(V)
        wsw = expm(np.pi / 2 * f(R.OMS)); eps = complex(v0.conj() @ wsw @ v0)
        ranks = {}; Xs = []
        for _ in range(200):
            c = rng.normal(size=10); Xs.append(sum(ci * Mi for ci, Mi in zip(c, mats)))
        vecs = [expm(-X) @ v0 for X in Xs]
        for k in range(6):
            if not b[k]: continue
            cols = np.array([np.concatenate([A_ @ vv for vv in vecs]) for A_ in b[k]]).T
            sv = np.linalg.svd(cols, compute_uv=False); ranks[str(k)] = dict(n_hom=len(b[k]), rank=int((sv > 1e-8 * sv.max()).sum()))
        # swap parity of the form: f(w g) = A rho(g^-1) rho(w^-1) v0
        wi = expm(-np.pi / 2 * f(R.OMS)); par = float(np.linalg.norm(wi @ v0 - eps.conjugate() * v0))
        out[str((p, q))] = dict(N_dim=int(N.shape[1]), swap_eig=[eps.real, eps.imag], saved_swap_consistent=bool(abs(abs(eps) - 1) < 1e-6 and par < 1e-6), ranks=ranks,
                                injective=all(v["rank"] == v["n_hom"] for v in ranks.values()))
        cp(f"a1 E7 way2 ({p},{q}): {out[str((p, q))]}")
        del mats
    return out


def main(stage):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if stage == "controls": res["planted_controls"] = controls(); cp(f"a1 planted controls pass={res['planted_controls']['pass']}")
    elif stage == "sectors":
        res.setdefault("sectors", {})
        for (p, q), rt in (((4, 8), 13.0), ((6, 6), 12.0), ((0, 2), 1.0), ((0, 4), 4.0)):
            t = time.time(); res["sectors"][str((p, q))] = analyse(p, q, rt); json.dump(res, open(OUT, "w"), indent=1, default=str)
            a = res["sectors"][str((p, q))]
            cp(f"a1 ({p},{q}) at {rt}: genuine={a['genuine_dim']} E1={a['E1']['outcome']} E2={a['E2']} E3={a['E3']['outcome']}({a['E3']['n_blocks_with_weight']} blocks) "
               f"E5={a['E5']['outcome']} E6={a['E6']['way1']['outcome']}/{a['E6']['way2']['outcome']} E7={a['E7_way1']} ({time.time()-t:.0f}s)")
    elif stage == "e4": res["E4_rows"] = e4_all()
    elif stage == "e7": res["E7_way2"] = e7_way2()
    json.dump(res, open(OUT, "w"), indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv[1])
