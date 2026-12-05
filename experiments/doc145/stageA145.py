"""Doc 145 stage A: the mode list of the G2 cone over the nearly-Kahler flag F = SU(3)/T^2 (rates in (-3, 4]),
U(2) (circle centraliser) invariants, brane-permutation parities, completeness bound. Ported from doc 137b
(rate2_137b.analyse / weitzenbock) to SU(3)/T^2. Criteria: criteria145.json (commit 4246b91). Originator: Shawn Dykes."""
import sys, os, json, math, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "doc137c"))
import flag145 as F
G, E = F.G, F.E
J, OMEGA2, REO, IMO = F.nk_structure(1)
GEN = np.diag([-2j, 1j, 1j])
U2 = [GEN, np.array([[0, 0, 0], [0, 0, 1], [0, -1, 0]], complex), np.array([[0, 0, 0], [0, 0, 1j], [0, 1j, 0]], complex),
      np.diag([0, 1j, -1j])]
LAM_MAX = 4.0


def null(M, tol=1e-8):
    if M.shape[1] == 0: return np.zeros((0, 0))
    if M.shape[0] == 0: return np.eye(M.shape[1])
    u, s, vh = np.linalg.svd(M); r = int((s > tol * max(1, s.max())).sum()); return vh[r:].conj().T


def rank(M, tol=1e-8):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1, s.max())).sum())


def coords(bf, bt, op):
    out = np.zeros((len(bt), len(bf)), complex)
    for j, A in enumerate(bf):
        R = op(A)
        for i, Bm in enumerate(bt): out[i, j] = np.sum(Bm.conj() * R)
    return out


W_OM = E.wedge_form(OMEGA2, 2, 0)
I_RE = np.array([E.iota[3][i] @ REO for i in range(6)]).T
I_OM = np.array([E.iota[2][i] @ OMEGA2 for i in range(6)]).T


def lam_from_mu(mu): return (-7 + math.sqrt(1 + 4 * mu)) / 2


def link_ops(V, kmax=5):
    b = {k: F.homH(V, k) for k in range(kmax + 1)}
    d = {k: F.dmat(V, k, b[k], b[k + 1]) for k in range(kmax)}
    return b, d


def first_order_system(b, d, lam):
    n1, n2, n3, n4 = (len(b[k]) for k in (1, 2, 3, 4)); Z = lambda r, c: np.zeros((r, c))
    return np.vstack([np.hstack([d[2], -(lam + 3) * np.eye(n3)]), np.hstack([Z(n4, n2), d[3]]),
                      np.hstack([d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])


def gauge_image(b, d, lam):
    n0, n1, n2 = (len(b[k]) for k in (0, 1, 2)); Z = lambda r, c: np.zeros((r, c))
    Wom = coords(b[0], b[2], lambda A: W_OM @ A) if n0 and n2 else np.zeros((n2, n0))
    Ire = coords(b[1], b[2], lambda A: I_RE @ A) if n1 and n2 else np.zeros((n2, n1))
    Iom = coords(b[1], b[1], lambda A: I_OM @ A) if n1 else np.zeros((n1, n1))
    zeta = np.hstack([-Wom, Ire]); tau = np.hstack([Z(n1, n0), Iom])
    return np.vstack([(lam + 3) * zeta - d[1] @ tau, d[2] @ zeta])


def analyse(V, b=None, d=None):
    if b is None: b, d = link_ops(V)
    n = [len(b[k]) for k in range(5)]
    res = {"homT_dims": n}
    res["d2"] = float(max([np.abs(d[k + 1] @ d[k]).max() if d[k].size and d[k + 1].size else 0.0 for k in range(3)]))
    res["lap0"] = sorted(np.round(np.linalg.eigvalsh(d[0].conj().T @ d[0]), 8).tolist()) if n[0] and n[1] else [0.0]
    K = null(d[1].conj().T) if n[2] else np.zeros((0, 0))
    if K.size:
        L2 = K.conj().T @ (d[2].conj().T @ d[2]) @ K; res["mu"] = sorted(np.linalg.eigvalsh((L2 + L2.conj().T) / 2).tolist())
    else: res["mu"] = []
    lams = sorted(set([round(lam_from_mu(m), 10) for m in res["mu"] if m > 1e-9 and -3 < lam_from_mu(m) <= LAM_MAX + 1e-9]) | {0.0})
    rates = {}
    for lam in lams:
        mu = (lam + 3) * (lam + 4); s_eig = sum(1 for x in res["mu"] if abs(x - mu) < 1e-6)
        Ssys = null(first_order_system(b, d, lam)) if n[2] and n[3] else np.zeros((n[2] + n[3], 0))
        s_sys = Ssys.shape[1]; g1 = g2 = 0
        if n[2] and s_sys:
            Lx = gauge_image(b, d, lam)
            g1 = s_sys + rank(Lx) - rank(np.hstack([Ssys, Lx]))
            Z = lambda r, c: np.zeros((r, c))
            dstar = np.vstack([np.hstack([-d[1].conj().T, Z(n[1], n[3])]), np.hstack([-(lam + 4) * np.eye(n[2]), d[2].conj().T])])
            N = null(dstar @ Lx); g2 = rank(Lx @ N) if N.size else 0
        rates[lam] = dict(mu=mu, S_eig=s_eig, S_sys=s_sys, gauge_w1=g1, gauge_w2=g2, genuine_w1=s_eig - g1, genuine_w2=s_sys - g2)
    res["rates"] = rates
    return res


def genuine_basis(b, d, lam):
    """orthonormal basis (columns, in (Hom2, Hom3) coordinates) of the solution space at rate lam orthogonal to the gauge image"""
    S = null(first_order_system(b, d, lam))
    Lx = gauge_image(b, d, lam)
    if Lx.size and rank(Lx):
        Ug = sl.orth(Lx); Gs = S.conj().T @ Ug                      # gauge directions inside S
        if rank(Gs): S = S @ null(Gs.conj().T)
    gauge = None
    if Lx.size and rank(Lx):
        S_all = null(first_order_system(b, d, lam)); Ug = sl.orth(Lx)
        inter = S_all @ sl.orth(S_all.conj().T @ Ug) if rank(S_all.conj().T @ Ug) else None
        gauge = inter
    return S, gauge


# ---------------- symmetries acting on sampled sections ----------------
PERM = {"c": np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], complex), "s": np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]], complex)}


def ad_m(g):
    """matrix N of X -> Ad(g) X on m (orthonormal G.m basis), assuming Ad(g) preserves m"""
    return np.array([[G.g(G.m[a], g @ G.m[b] @ np.linalg.inv(g)) for b in range(6)] for a in range(6)])


def conj_m():
    return np.array([[G.g(G.m[a], G.m[b].conj()) for b in range(6)] for a in range(6)]).real


def pullback7(N6, k):
    """(N^* a)(e_I) = a(N e_i1, ...), N acts as identity on e0 = dr; Lambda^k(R^7) in Ext(7) ordering"""
    N = np.eye(7); N[1:, 1:] = N6
    import itertools
    basis = list(itertools.combinations(range(7), k))
    M = np.zeros((len(basis), len(basis)))
    for a, I in enumerate(basis):
        for c, Jx in enumerate(basis): M[a, c] = np.linalg.det(N[np.ix_(Jx, I)])
    return M


def group_rep(V, g):
    """rho_V(g) for g in SU(3) via the Lie algebra (principal log, central phase removed: V_{k,k} has trivial centre action)"""
    X = sl.logm(g); X = X - np.trace(X) / 3 * np.eye(3)
    return sl.expm(V["f"](X))


def section_vals(Am, V, v, gs):
    """Am: (35 x dV) map to Lambda^3(R^7); values A rho(g)^-1 v at the points gs"""
    return np.array([Am @ np.linalg.solve(group_rep(V, g), v) for g in gs])


def sym_op(kind):
    """returns (point map g -> g', pullback matrix P on Lambda^3(R^7)) for R_c, R_s, sigma, tau = R_s o sigma"""
    if kind in ("c", "s"):
        n = PERM[kind]; N = ad_m(np.linalg.inv(n)).real
        return (lambda g: g @ n), pullback7(N, 3)
    if kind == "sigma":
        return (lambda g: g.conj()), pullback7(conj_m(), 3)
    if kind == "tau":
        f1, P1 = sym_op("s"); f2, P2 = sym_op("sigma")
        return (lambda g: f1(f2(g))), P2 @ P1
    raise ValueError(kind)


def weitzenbock():
    k = 2; eps = lambda kk, i: E.eps[kk][i]; iot = lambda kk, i: E.iota[kk][i]; d0 = G.d0; nh = len(G.h)
    Ch = np.zeros((6, 6, nh))
    for i in range(6):
        for j in range(6):
            Zb = G.m[i] @ G.m[j] - G.m[j] @ G.m[i]
            for a in range(nh): Ch[i, j, a] = G.g(G.h[a], Zb)
    T = []
    for c in range(6):
        Tc = sum(G.C[j, i, c] * eps(k - 1, j) @ iot(k, i) for i in range(6) for j in range(6))
        T.append(Tc - d0[k].T @ eps(k, c) + iot(k + 1, c) @ d0[k] + d0[k - 1] @ iot(k, c) - eps(k - 1, c) @ d0[k - 1].T)
    P0 = d0[k].T @ d0[k] + d0[k - 1] @ d0[k - 1].T + sum(D @ D for D in G.Dh[k])
    P0 = P0 + sum(eps(k - 1, j) @ iot(k, i) @ sum(Ch[j, i, a] * G.Dh[k][a] for a in range(nh)) for i in range(6) for j in range(6))
    t = float(np.sqrt(np.linalg.norm(sum(Tc @ Tc.T for Tc in T), 2))); pmin = float(np.linalg.eigvalsh((P0 + P0.T) / 2).min())

    def check(V, cas):
        err = 0.0
        for A in F.homH(V, 2):
            dA = d0[k] @ A - sum(eps(k, i) @ A @ V["m"][i] for i in range(6))
            dtdA = d0[k].T @ dA + sum(iot(k + 1, i) @ dA @ V["m"][i] for i in range(6))
            dtA = d0[k - 1].T @ A + sum(iot(k, i) @ A @ V["m"][i] for i in range(6))
            ddtA = d0[k - 1] @ dtA - sum(eps(k - 1, i) @ dtA @ V["m"][i] for i in range(6))
            form = cas * A + sum(T[c] @ A @ V["m"][c] for c in range(6)) + P0 @ A
            err = max(err, float(np.abs(form - dtdA - ddtA).max()))
        return err
    return t, pmin, check


def cas_threshold(mu, t, pmin):
    x = (t + math.sqrt(t * t + 4 * (mu - pmin))) / 2; return x * x


def lam_complete(cas_next, t, pmin):
    return lam_from_mu(cas_next - t * math.sqrt(cas_next) + pmin)


def solution_split(b, d, lam):
    """S: orthonormal basis of all closed+coclosed solutions at rate lam (Hom2+Hom3 coords); I: basis of S ∩ gauge image"""
    S = null(first_order_system(b, d, lam))
    if S.shape[1] == 0: return S, S
    Lx = gauge_image(b, d, lam)
    if not Lx.size or rank(Lx) == 0: return S, np.zeros((S.shape[0], 0))
    Ux = sl.orth(Lx)
    N = null(np.hstack([S, -Ux]))
    I = sl.orth(S @ N[:S.shape[1]]) if N.size else np.zeros((S.shape[0], 0))
    return S, I


def to_A(b, c):
    import g2alg as A7
    n2 = len(b[2])
    return A7.emb(2, True) @ sum(ci * B for ci, B in zip(c[:n2], b[2])) + A7.emb(3, False) @ sum(ci * B for ci, B in zip(c[n2:], b[3]))


def sym_matrices(V, b, S, v, gs, eps):
    """matrices of the symmetry ops (c, tau) on the U(2)-invariant sections of the solution space S; returns dict and fit residuals"""
    secs = [section_vals(to_A(b, S[:, j]), V, v, gs).ravel() for j in range(S.shape[1])]
    Mx = np.array(secs).T
    out = {}
    for kind in ("c", "tau"):
        f, P = sym_op(kind)
        Ts = np.array([eps[kind] * np.array([P @ x for x in section_vals(to_A(b, S[:, j]), V, v, [f(g) for g in gs])]).ravel()
                       for j in range(S.shape[1])]).T
        Mk, *_ = np.linalg.lstsq(Mx, Ts, rcond=None)
        out[kind] = (Mk, float(np.abs(Mx @ Mk - Ts).max() / max(np.abs(Ts).max(), 1e-300)))
    return out, rank(Mx, 1e-9)


def all_irreps_upto(cmax):
    out = []
    for k in range(0, 14):
        for l in range(0, k + 1):
            c = F.cas_formula(k, l)
            if c <= cmax + 1e-9: out.append(((k, l), c))
    return sorted(out, key=lambda x: x[1])


def main(cas_cap=100.0, seed=5):
    import g2alg as A7
    t0 = time.time(); res = {"originator": "Shawn Dykes", "criteria_commit": "4246b91"}
    PHI0 = A7.emb(3, False) @ REO - A7.emb(2, True) @ OMEGA2
    t, pmin, wcheck = weitzenbock()
    J_, om, re, im = F.nk_structure(1)
    nk = dict(ReOmega_sq=float(re @ re), omega_sq=float(om @ om), J2_plus_1=float(np.abs(J_ @ J_ + np.eye(6)).max()),
              dImOmega_minus_2omega2=float(np.abs(G.d0[3] @ im - 2 * (E.wedge_form(om, 2, 2) @ om)).max()))
    eps = {k: float(np.sign((sym_op(k)[1] @ PHI0) @ PHI0)) for k in ("c", "s", "sigma", "tau")}
    eps_err = {k: float(np.abs(sym_op(k)[1] @ PHI0 - eps[k] * PHI0).max()) for k in eps}
    # circle normalisation: sigma(GEN) = -GEN, R_n commutes with left actions
    res["symmetries"] = dict(sign_on_phiC=eps, err=eps_err, sigma_GEN_plus_GEN=float(np.abs(GEN.conj() + GEN).max()),
                             note="R_c and tau = R_s o sigma fix phi_C; tau inverts the circle (sigma GEN = -GEN), R_c commutes with it")
    rng = np.random.default_rng(seed)
    gs = [sl.expm(sum(c * b for c, b in zip(rng.normal(size=8), F.B))) for _ in range(8)]
    table = {}; wf = 0.0; modes = []
    irr_list = all_irreps_upto(cas_cap)
    for (k, l), cf in irr_list:
        V, lab, cas = F.irrep(k, l); b, d = link_ops(V); a = analyse(V, b, d)
        if (k, l) != (0, 0): wf = max(wf, wcheck(V, cas))
        u2 = null(np.vstack([V["f"](X) for X in U2])) if V["dim"] > 1 else np.ones((1, 1), complex)
        rec = dict(dim=V["dim"], casimir=cas, casimir_formula=cf, u2_inv=int(u2.shape[1]), **a)
        rec["rates"] = {str(round(x, 6)): r for x, r in a["rates"].items()}
        par = {}
        if u2.shape[1] == 1:
            v = u2[:, 0]
            for lam, r in a["rates"].items():
                Sx, I = solution_split(b, d, lam)
                if Sx.shape[1] == 0: continue
                M, rk = sym_matrices(V, b, Sx, v, gs, eps)

                def fixdim(Bs, kinds):
                    if Bs.shape[1] == 0: return 0
                    C = Sx.conj().T @ Bs
                    return null(np.vstack([(M[kk][0] - np.eye(Sx.shape[1])) @ C for kk in kinds])).shape[1]
                par[str(round(lam, 6))] = dict(S=int(Sx.shape[1]), gauge=int(I.shape[1]), section_rank=int(rk),
                                               fit_residual=max(M[kk][1] for kk in M),
                                               genuine_u2=int(Sx.shape[1] - I.shape[1]),
                                               genuine_u2_Z3_even=fixdim(Sx, ["c"]) - fixdim(I, ["c"]),
                                               genuine_u2_S3_even=fixdim(Sx, ["c", "tau"]) - fixdim(I, ["c", "tau"]),
                                               eig_c=[str(np.round(x, 6)) for x in np.linalg.eigvals(M["c"][0])],
                                               eig_tau=[str(np.round(x, 6)) for x in np.linalg.eigvals(M["tau"][0])])
                if lam > 1e-9 and par[str(round(lam, 6))]["genuine_u2"] > 0:
                    modes.append(dict(irrep=str((k, l)), rate=float(lam), **{kk: par[str(round(lam, 6))][kk] for kk in ("genuine_u2", "genuine_u2_Z3_even", "genuine_u2_S3_even")}))
        rec["parity"] = par
        table[str((k, l))] = rec
        print((k, l), V["dim"], round(cas, 4), "u2", u2.shape[1], {kk: (r["genuine_w1"], r["gauge_w1"]) for kk, r in rec["rates"].items()}, round(time.time() - t0, 1), flush=True)
    res["A0_nearly_kahler"] = dict(nk, pass_=bool(abs(nk["ReOmega_sq"] - 4) < 1e-12 and nk["dImOmega_minus_2omega2"] < 1e-12 and nk["J2_plus_1"] < 1e-12))
    d2 = max(v["d2"] for v in table.values())
    p1 = {kk: (v["lap0"][0] if v["lap0"] else None, v["casimir_formula"]) for kk, v in table.items() if kk != "(0, 0)" and v["homT_dims"][0]}
    p1ok = all(abs(x - y) < 1e-8 for x, y in p1.values())
    neg = [dict(irrep=kk, rate=float(lam), genuine=r["genuine_w1"]) for kk, v in table.items() for lam, r in v["rates"].items() if -3 < float(lam) < -1e-9 and r["genuine_w1"]]
    r0 = {kk: dict(S=v["rates"]["0.0"]["S_sys"], genuine=v["rates"]["0.0"]["genuine_w1"]) for kk, v in table.items() if "0.0" in v["rates"] and v["rates"]["0.0"]["S_sys"]}
    p4 = table["(1, 1)"]["rates"].get("1.772002")
    u2where = {kk: v["u2_inv"] for kk, v in table.items() if v["u2_inv"]}
    res["predictions"] = dict(
        P1=dict(values=p1, pass_=p1ok), P2=dict(genuine_negative=neg, pass_=not neg),
        P3=dict(rate0=r0, pass_=bool(r0 == {"(0, 0)": dict(S=1, genuine=0), "(1, 1)": dict(S=1, genuine=1)}),
                note="the scaling (0,0) is L_{r d/dr} phi_C = 3 phi_C, so the algorithm counts it as gauge, as doc 137b B2 did"),
        P4=dict(rate_1772=p4, pass_=bool(p4 and p4["genuine_w1"] == 0)),
        P5=dict(u2_invariant_irreps=u2where, pass_=all(eval(kk)[0] == eval(kk)[1] and n == 1 for kk, n in u2where.items())))
    two_ways = all(r["S_eig"] == r["S_sys"] and r["gauge_w1"] == r["gauge_w2"] for v in table.values() for r in v["rates"].values())
    scanned = {eval(kk) for kk in table}
    nxt = min(c for l, c in all_irreps_upto(400) if l not in scanned)
    lamc = lam_complete(nxt, t, pmin)
    full_list = sorted([dict(irrep=kk, rate=float(lam), mu=r["mu"], genuine=r["genuine_w1"], gauge=r["gauge_w1"], u2_inv=v["u2_inv"])
                        for kk, v in table.items() for lam, r in v["rates"].items() if r["S_sys"]], key=lambda x: (x["rate"], x["irrep"]))
    res["A1_scan"] = dict(d_squared_max=d2, weitzenbock_formula_err=wf, bound_t=t, bound_P0_min=pmin, irreps_scanned=sorted(table, key=lambda x: table[x]["casimir"]),
                          next_unscanned_casimir=nxt, complete_below_rate=lamc, two_ways_agree=two_ways,
                          pass_=bool(d2 < 1e-10 and wf < 1e-10 and two_ways and lamc >= LAM_MAX))
    res["A2_mode_list"] = full_list
    modes = sorted(modes, key=lambda m: m["rate"])
    s3 = [m for m in modes if m["genuine_u2_S3_even"] > 0]; z3 = [m for m in modes if m["genuine_u2_Z3_even"] > 0]
    res["A3_selection"] = dict(u2_genuine_positive=modes, u2_Z3_even=z3, u2_S3_even=s3, main_mode=s3[0] if s3 else None,
                               rule="lowest-rate genuine, U(2)-invariant, S3-even (R_c and tau) mode at lambda > 0")
    res["outcome_stageA"] = "MAIN_MODE_SELECTED" if s3 and s3[0]["rate"] <= LAM_MAX else "NO_ALLOWED_TIP_MODE_BELOW_4"
    res["table"] = table; res["secs"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results145_stageA.json"), "w"), indent=1, default=str)
    lines = [f"{kk}: {json.dumps(res[kk], default=str)}" for kk in ("symmetries", "A0_nearly_kahler", "predictions", "A1_scan", "A3_selection", "outcome_stageA")]
    lines.append("mode list (rate, irrep, genuine, gauge, U(2)-inv):")
    lines += [f"  {m['rate']:.6f} {m['irrep']} genuine={m['genuine']} gauge={m['gauge']} u2={m['u2_inv']}" for m in full_list]
    lines.append(f"secs {res['secs']}")
    open(os.path.join(HERE, "log145_stageA.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
