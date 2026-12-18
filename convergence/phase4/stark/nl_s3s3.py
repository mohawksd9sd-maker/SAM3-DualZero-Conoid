"""STARK Phase 4: the ACTUAL nonlinear formal recursion of the K-invariant lambda1-mode on the G2 cone over nearly Kahler S3xS3.
phi = phi_C + sum_j t^j r^{j lam1} eta_j (cone orthonormal frame), lam1 = (-7+sqrt97)/2, K = diag SU(2)_12 x SU(2)_3.
Level j: d eta_j = 0 and d(Theta'(eta_j) + S_j) = 0 at rate j*lam1, S_j = t^j coefficient of Theta(phi_C + sum_{i<j} t^i eta_i)
(exact power series of Hitchin's map, pointwise), sources sampled on G = SU(2)^3 and Frobenius-projected onto the K-invariant
sectors (a,a,0) (one K-invariant vector each), minimum-norm (Moore-Penrose) solution per sector = the releases' gauge.
Machinery: released core137e (Section/Sampler/fit/solve_sector, CP3 doc 137e) re-pointed to S3xS3 exactly as hdr.py does for the
pencil; exact Taylor-mode Theta' (taylor137d); a K-family lean builder with Casimir-eigenspace projection (more accurate than lowering).
Writes results/nl/level_N.json and the eta_N pickle per level (resumable)."""
import sys, os, json, time, math, pickle, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lean3 import *            # hdr: np, sp, S, FL, G, C, L, A, S2, PHI0, ...
from lean3 import _rep3
from scipy.sparse.linalg import expm_multiply
import taylor137d as TX
OUT = os.path.join(HERE, "..", "..", "results", "nl"); os.makedirs(OUT, exist_ok=True)
lam1 = (-7 + math.sqrt(97)) / 2
f0x, D1x, Hx = TX.derivs_exact(PHI0)
D1fd = S2._cache["d"][1] if "d" in S2._cache else S2.theta_derivs()[1]
S2._cache["d"] = (f0x, D1x, Hx, (0.0, 0.0)); L._D1 = D1x
def D1(): return D1x
# ---------------- fast exact Hitchin power series (same formulas as core137e.series_poly) ----------------
PERM = np.array(list(itertools.permutations(range(7))))
def _par(p):
    p = list(p); s = 1
    for i in range(7):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s
SGN = np.array([_par(p) for p in PERM], float)
B4 = A.E7.basis[4]; I3 = np.zeros((35, 6, 3), int); SG3 = np.zeros((35, 6))
for qi, Q in enumerate(B4):
    comp = [i for i in range(7) if i not in Q]
    for oi, o in enumerate(itertools.permutations(comp)):
        I3[qi, oi] = o; SG3[qi, oi] = _par(list(o) + list(Q))
def epsc(T):  # (1/6) eps_{ijk lmno} T_ijk, compressed on the 4-form basis
    return (T[I3[..., 0], I3[..., 1], I3[..., 2]] * SG3).sum(1) / 6.0
def series_fast(phis, order):
    P = [C.full3(p) for p in phis]; K = len(P)
    X = [p[:, PERM[:, 0], PERM[:, 1]] for p in P]; Y = [p[:, PERM[:, 2], PERM[:, 3]] for p in P]; Wt = [SGN * p[PERM[:, 4], PERM[:, 5], PERM[:, 6]] for p in P]
    Bk = []
    for n in range(order + 1):
        acc = np.zeros((7, 7), complex)
        for i in range(min(n, K - 1) + 1):
            for j in range(min(n - i, K - 1) + 1):
                k = n - i - j
                if k < K: acc = acc + (X[i] * Wt[k]) @ Y[j].T
        Bk.append(acc / 144.0)
    B0i = np.linalg.inv(Bk[0].real).astype(complex); Bi = [B0i]
    for n in range(1, order + 1): Bi.append(-B0i @ sum(Bk[k] @ Bi[n - k] for k in range(1, n + 1)))
    Lg = [math.log(np.linalg.det(Bk[0].real))] + [sum(k * np.trace(Bi[n - k] @ Bk[k]) for k in range(1, n + 1)) / n for n in range(1, order + 1)]
    a = 4.0 / 9.0; s = [math.exp(a * Lg[0])]
    for n in range(1, order + 1): s.append(sum(k * a * Lg[k] * s[n - k] for k in range(1, n + 1)) / n)
    Wp = [sum(np.einsum('jb,kc->jkbc', Bi[j], Bi[q - j]) for j in range(q + 1)) for q in range(order + 1)]
    Yr = [sum(np.einsum('ia,abc->ibc', Bi[r - m], P[m]) for m in range(min(r, K - 1) + 1)) for r in range(order + 1)]
    Cn = [epsc(sum(np.einsum('ibc,jkbc->ijk', Yr[r], Wp[n - r]) for r in range(n + 1))) for n in range(order + 1)]
    return [sum(s[p] * Cn[n - p] for p in range(n + 1)) for n in range(order + 1)]
# ---------------- K-family sectors (a,a,0): Casimir-eigenspace lean basis ----------------
Hc = np.diag([1.0, -1.0]).astype(complex); Ec = np.array([[0, 1], [0, 0]], complex); Fc = Ec.T.copy()
SECT = {}
def sector(a, smax=8):
    if a in SECT: return SECT[a]
    rho, dg, dim = _rep3(a, a, 0); Hd, Ed, Fd = dg(Hc), dg(Ec), dg(Fc); FE = (Fd @ Ed).tocsr()
    w = np.real(Hd.diagonal()); cols = []; v0 = None
    for wt in range(-smax, smax + 1, 2):
        idx = np.where(np.abs(w - wt) < 1e-9)[0]
        if not len(idx): continue
        Cw = FE[idx][:, idx].toarray() + (wt * wt / 4 + wt / 2) * np.eye(len(idx)); Cw = (Cw + Cw.conj().T) / 2
        ev, U = np.linalg.eigh(Cw); keep = ev < (smax / 2) * (smax / 2 + 1) + 1.0
        for q in np.where(keep)[0]:
            v = np.zeros(dim, complex); v[idx] = U[:, q]; cols.append(v)
            if wt == 0 and abs(ev[q]) < 1e-6: v0 = v.copy()
    P = np.array(cols).T; PH = P.conj().T
    comp = lambda X: PH @ (rho(X) @ P)
    Vr = {"m": [comp(X) for X in G.m], "h": [comp(X) for X in G.h], "dim": P.shape[1], "f": comp}
    inv_err = max(float(np.abs(rho(X) @ P - P @ comp(X)).max()) for X in G.h)
    kinv = max(float(np.abs(rho(X) @ v0).max()) for X in [S.blk(t, t, 0 * t) for t in S.tau] + [S.blk(0 * t, 0 * t, t) for t in S.tau])
    b = {k: FL.homH_kron(Vr, k) for k in range(6)}; d = {k: FL.dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    op = dict(pq=(a, a, 0), b=b, d=d, cas=3.0 * a * (a + 2), dim=dim, swap=None)
    bf = {k: [B @ PH for B in b[k]] for k in range(6)}
    irr = dict(V={"f": rho, "dim": dim}, inv=v0[:, None], pq=(a, a, 0), cas=3.0 * a * (a + 2))
    C._IRR[(a, a, 0)] = irr
    SECT[a] = dict(op=op, bf=bf, d=d, irr=irr, inv_err=inv_err, kinv_err=kinv, low=P.shape[1])
    return SECT[a]
OPS = {}
def ops_for(a):
    s = sector(a); OPS[(a, a, 0)] = (s["bf"], s["d"]); return OPS
def sec_norm(Am, dim): return float(np.linalg.norm(Am) / math.sqrt(dim))   # L2(G) norm of A rho(g^-1) v, |v| = 1 (Schur)
# ---------------- seed ----------------
def seed():
    s = sector(2); bf, d = s["bf"], s["d"]
    Ah = S2.mode(None, bf, d, lam1)
    fo = S2.first_order_checks(None, bf, d, lam1, Ah)
    nrm = sec_norm(Ah, s["irr"]["V"]["dim"]); Ah = Ah / nrm
    return C.Section([(s["irr"], Ah, np.ones(1))]), fo
def nullsp(Mx, tol=1e-10):
    U, sv, Vh = np.linalg.svd(Mx); rk = int((sv > tol * max(sv.max(), 1e-300)).sum()); return Vh[rk:].conj().T
def level(N, etas, seedv=1):
    t0 = time.time(); cands = [sector(a)["irr"] for a in range(0, 2 * N + 1, 2)]
    for a in range(0, 2 * N + 1, 2): ops_for(a)
    ncol = sum(len(OPS[c["pq"]][0][3]) + len(OPS[c["pq"]][0][4]) for c in cands)
    ns = max(60, int(math.ceil(3 * ncol / 35)))
    smp = C.Sampler(C.sample_points_s3(ns, 1000 * seedv + N))
    vals = [e.values(smp) for e in etas]
    F = np.array([series_fast([PHI0] + [v[s_] for v in vals], N)[N] for s_ in range(ns)]); tser = time.time() - t0
    fitc, fres, cond = C.fit(F, smp, cands, OPS)
    lam = N * lam1; recs = {}; terms = []; tot2 = 0.0
    for irr in cands:
        a = irr["pq"][0]; s = SECT[a]; cc = fitc.get(irr["pq"], {}).get(0)
        if cc is None: continue
        s3, s4 = cc[3], cc[4]; src = np.concatenate([s3, s4]); nrm = float(np.linalg.norm(src))
        rec = dict(a=a, root=float((-7 + math.sqrt(1 + 12 * a * (a + 2))) / 2), dist=float(abs(lam - (-7 + math.sqrt(1 + 12 * a * (a + 2))) / 2)), src_coef_norm=nrm)
        if nrm < 1e-13: recs[str(a)] = rec; continue
        bfa = OPS[irr["pq"]][0]; D4chk = S2.d_cone(OPS[irr["pq"]][1], 4, lam, len(bfa[3]), len(bfa[4]))
        rel = float(np.linalg.norm(D4chk @ src) / (np.linalg.norm(D4chk, 2) * nrm)); rec["dS_rel"] = rel
        if rel < 1e-11:   # source already closed (d S_N = 0 up to round-off): eta_N = 0 in this sector (min-norm), trivially solvable
            rec.update(closed_source=True, residual_lstsq=0.0, residual_leftnull=0.0, eta_coef_norm=0.0, eta_sec_norm=0.0); recs[str(a)] = rec; continue
        Am, r2, aux = C.solve_sector(irr, OPS, D1x, lam, s3, s4)
        rec.update(residual_lstsq=r2["residual_lstsq"], residual_leftnull=r2["residual_leftnull"], kernel_dim=r2["kernel_dim"], cokernel_dim=r2["cokernel_dim"])
        # Phase-2 comparison: worst-case ||T_N|| in this sector vs the actual gain, admissibility, share along y*
        op = s["op"]; D3f, D4f, Tp, Mf = L.pencil(op); Tg, _ = L.T_matrix(op)
        Mx = aux["M"]; D4x = D4f(lam); nt = D3f(lam).shape[0]; Fm = np.vstack([np.zeros((nt, D4x.shape[1])), -D4x])
        Z = nullsp(Tg @ D4x) if Tg.size else np.eye(D4x.shape[1])
        U_, sv, Vh = np.linalg.svd(Mx); nz = sv > 1e-10 * sv.max()
        Mp = (Vh[:len(sv)][nz].conj().T / sv[nz]) @ U_[:, :len(sv)][:, nz].conj().T
        Tj = Mp @ Fm @ Z; nT = float(np.linalg.svd(Tj, compute_uv=False).max()) if Tj.size else 0.0
        f = Fm @ src; ystar = U_[:, :len(sv)][:, nz][:, -1]
        x = aux["x"]; gain = float(np.linalg.norm(x) / nrm)
        adm = float(np.linalg.norm(Tg @ (D4x @ src)) / max(np.linalg.norm(D4x @ src), 1e-300)) if Tg.size else 0.0
        rec.update(eta_coef_norm=float(np.linalg.norm(x)), eta_sec_norm=sec_norm(Am, irr["V"]["dim"]), normT=nT, actual_gain=gain, gain_over_normT=gain / nT if nT else None,
                   share_along_ystar=float(abs(ystar.conj() @ f) / max(np.linalg.norm(f), 1e-300)), admissibility_residual=adm, smin_rel=float(sv[nz].min() / sv.max()))
        tot2 += rec["eta_sec_norm"] ** 2
        recs[str(a)] = rec; terms.append((irr, Am, np.ones(1)))
    near = min((r for r in recs.values() if "eta_coef_norm" in r and r["a"] > 0), key=lambda r: r["dist"], default=None)
    info = dict(N=N, rate=lam, ns=ns, ncol=ncol, fit_residual=fres, fit_cond=cond, eta_norm=math.sqrt(tot2), F_rms=float(np.sqrt(np.mean(np.abs(F) ** 2))),
                nearest=near, max_residual=max([max(r.get("residual_lstsq", 0), r.get("residual_leftnull", 0)) for r in recs.values()] + [0]),
                series_secs=round(tser, 1), secs=round(time.time() - t0, 1), sectors=recs)
    return C.Section(terms), info
def sample_points_s3(n, seed):
    rng = np.random.default_rng(seed); return [sum(c * X for c, X in zip(rng.normal(size=9) * 1.5, G.all)) for _ in range(n)]
C.sample_points_s3 = sample_points_s3
def save_sec(sec, fn): pickle.dump([(irr["pq"][0], Am) for irr, Am, c in sec.terms], open(fn, "wb"))
def load_sec(fn): return C.Section([(sector(a)["irr"], Am, np.ones(1)) for a, Am in pickle.load(open(fn, "rb"))])
if __name__ == "__main__":
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    e1, fo = seed()
    hdr = dict(lam1=lam1, D1_exact_vs_fd_max=float(np.abs(D1x - D1fd).max()), first_order=fo, sector2=dict(inv_err=SECT[2]["inv_err"], kinv_err=SECT[2]["kinv_err"], low=SECT[2]["low"]))
    # validation: fast series == released core137e.series_poly, and t^2 coefficient == (1/2) Theta''(eta1, eta1) (exact Hessian)
    smp = C.Sampler(C.sample_points_s3(4, 7)); v1 = e1.values(smp); rng = np.random.default_rng(3)
    errs = []
    for s_ in range(4):
        extra = [v1[s_] * 0.7, (rng.normal(size=35) + 1j * rng.normal(size=35)) * 0.3, (rng.normal(size=35) + 1j * rng.normal(size=35)) * 0.2]
        a1 = series_fast([PHI0, v1[s_]] + extra, 4); a2 = C.series_poly([PHI0, v1[s_]] + extra, 4)
        errs.append(max(float(np.abs(x - y).max() / max(np.abs(y).max(), 1e-300)) for x, y in zip(a1, a2)))
    h2 = max(float(np.abs(series_fast([PHI0, v1[s_]], 2)[2] - 0.5 * np.einsum('kab,a,b->k', Hx, v1[s_], v1[s_])).max()) for s_ in range(4))
    hdr.update(series_fast_vs_core137e_max_rel=max(errs), t2_vs_half_hessian_max_abs=h2)
    json.dump(hdr, open(os.path.join(OUT, "header.json"), "w"), indent=1, default=str); print("header", json.dumps(hdr, default=str)[:1500], flush=True)
    etas = [e1]
    for N in range(2, NMAX + 1):
        fn = os.path.join(OUT, f"eta_{N}.pkl")
        if os.path.exists(fn) and os.path.exists(os.path.join(OUT, f"level_{N}.json")): etas.append(load_sec(fn)); continue
        eN, info = level(N, etas); save_sec(eN, fn); etas.append(eN)
        json.dump(info, open(os.path.join(OUT, f"level_{N}.json"), "w"), indent=1, default=str)
        nr = info["nearest"] or {}
        print(time.strftime("%H:%M:%S"), f"N={N} rate {info['rate']:.4f} |eta_N|={info['eta_norm']:.4e} root={info['eta_norm']**(1/N):.4f} fit_res {info['fit_residual']:.1e} maxres {info['max_residual']:.1e} "
              f"nearest a={nr.get('a')} dist {nr.get('dist', 0):.4f} |T|={nr.get('normT', 0):.2f} actual gain {nr.get('actual_gain', 0):.3f} share {nr.get('share_along_ystar', 0):.3f} adm {nr.get('admissibility_residual', 0):.1e} ({info['secs']}s)", flush=True)
