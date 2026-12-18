"""SAM-3 (originator: Shawn Dykes). Phase 2 [C]: norm of the order-j solution operator on the K-family sectors (a,a,0) of C(S3xS3).
In sector W at rate lam = j*lam1:  T_j = M(lam)^+ [0; -D4(lam)] restricted to admissible sources Z = ker(T_G2 D4(lam)) (the sources
satisfy the G2 identity rows by Lemma B). M^+ is the Moore-Penrose inverse (minimum-norm solution, i.e. the gauge choice of the releases).
Norm: operator 2-norm in orthonormal Hom_H bases = L2(link) operator norm on the sector (Schur orthogonality).
Also: smallest non-zero singular value of M(lam), its left vector y*, and for random admissible sources s (Gaussian on Z, 8 seeds)
the gain |T_j s|/|s| and the share |y*^H f|/|f| of f = [0; -D4 s] along y*."""
import json, time, sys
from lean import *
lam1 = (-7 + np.sqrt(97)) / 2
JMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
def root(a): return (-7 + np.sqrt(1 + 12 * a * (a + 2))) / 2
def nullsp(A, tol=1e-10):
    U, s, Vh = np.linalg.svd(A); rk = int((s > tol * max(s.max(), 1e-300)).sum()); return Vh[rk:].conj().T
ops = {}; out = dict(originator="Shawn Dykes", lam1=lam1, JMAX=JMAX, norm="operator 2-norm, orthonormal Hom_H bases (L2 on the sector)", sectors={}, by_j={})
t0 = time.time()
for a in range(0, 2 * JMAX + 1, 2):
    op = build_lean(a); D3, D4, Tp, M = L.pencil(op); Tg, tres = L.T_matrix(op)
    lf = (1.0, 2.37, 5.0, 7.61); Lhs = np.hstack([D3(l) for l in lf]); Rhs = -np.hstack([Tg @ D4(l) @ Tp for l in lf])
    aT, *_ = np.linalg.lstsq(Lhs.T, Rhs.T, rcond=None); n2 = float(np.linalg.norm(aT.T @ Lhs - Rhs) / max(np.linalg.norm(Rhs), 1e-300))
    ops[a] = (D3, D4, Tp, M, Tg)
    out["sectors"][str(a)] = dict(cas=3.0 * a * (a + 2), root=float(root(a)), inv_err=op["inv_err"], N2_residual=n2, T_proj_residual=float(tres),
                                  homs=[len(op["b"][k]) for k in range(6)])
    print(f"built a={a} inv_err {op['inv_err']:.1e} N2 {n2:.1e} ({time.time()-t0:.0f}s)", flush=True)
rng = np.random.default_rng(2026)
for j in range(2, JMAX + 1):
    lam = j * lam1; recs = {}
    for a in range(0, 2 * j + 1, 2):
        D3, D4, Tp, M, Tg = ops[a]
        Mx = M(lam); D4x = D4(lam); nt = D3(lam).shape[0]
        F = np.vstack([np.zeros((nt, D4x.shape[1])), -D4x])
        Z = nullsp(Tg @ D4x) if Tg.size else np.eye(D4x.shape[1])
        U, s, Vh = np.linalg.svd(Mx); smax = s.max(); nz = s > 1e-10 * smax
        Mp = (Vh[:len(s)][nz].conj().T / s[nz]) @ U[:, :len(s)][:, nz].conj().T
        Tj = Mp @ F @ Z
        res = float(np.linalg.norm(Mx @ Tj - F @ Z) / max(np.linalg.norm(F @ Z), 1e-300))
        nT = float(np.linalg.svd(Tj, compute_uv=False).max()) if Tj.size else 0.0
        ystar = U[:, :len(s)][:, nz][:, -1]; smin = float(s[nz].min())
        gains, shares = [], []
        for _ in range(8):
            x = Z @ (rng.normal(size=Z.shape[1]) + 1j * rng.normal(size=Z.shape[1])); f = F @ x
            gains.append(float(np.linalg.norm(Tj @ np.linalg.lstsq(Z, x, rcond=None)[0]) / np.linalg.norm(x)))
            shares.append(float(abs(ystar.conj() @ f) / np.linalg.norm(f)))
        recs[str(a)] = dict(dist_to_root=float(abs(lam - root(a))), normT=nT, range_residual=res, smin_rel=smin / smax, admissible_dim=int(Z.shape[1]),
                            random_gain_median=float(np.median(gains)), random_gain_max=float(max(gains)), share_along_ystar_median=float(np.median(shares)))
    worst = max(recs, key=lambda k: recs[k]["normT"]); near = min(recs, key=lambda k: recs[k]["dist_to_root"])
    out["by_j"][str(j)] = dict(rate=lam, max_normT=recs[worst]["normT"], argmax_a=int(worst), nearest_a=int(near), nearest_dist=recs[near]["dist_to_root"],
                               normT_at_nearest=recs[near]["normT"], max_range_residual=max(r["range_residual"] for r in recs.values()), sectors=recs)
    print(f"j={j} rate {lam:.4f} max|T| {recs[worst]['normT']:.3f} (a={worst}) nearest a={near} dist {recs[near]['dist_to_root']:.4f} |T| there {recs[near]['normT']:.3f} gain_med {recs[near]['random_gain_median']:.3f} share {recs[near]['share_along_ystar_median']:.3f} res {out['by_j'][str(j)]['max_range_residual']:.1e}", flush=True)
json.dump(out, open("../numerics/tj_norms.json", "w"), indent=1)
print("done", time.time() - t0)
