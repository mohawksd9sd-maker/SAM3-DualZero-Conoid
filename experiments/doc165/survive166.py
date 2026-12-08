"""Doc 166: survival test of the Z3-symmetric rate-1 mode triplet on C(S^3xS^3).
Level 2: explicit second-order solve (port of doc 137c). Levels 2-4 (and beyond): doc 146-style sector pencil test of hypothesis H
on every SU(2)^3 sector reachable from V^(x)k, k<=4. Originator: Shawn Dykes. Free, local, light."""
import sys, os, json, math, time, itertools
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "2")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("doc137e", "doc137c", "doc137b", "doc137", "doc146", "doc145"): sys.path.insert(0, os.path.join(HERE, "..", sub))
import s3s3_165 as S
FL = S.FL
G = S.Geo(1.0 / 3.0); FL.G = G; FL.E = G.ext
J, OM, REO, IMO = S.nk_structure_for(G, G.ext, -1)  # sign -1: the orientation for which phi_C = r^3 ReOmega - r^2 dr^omega is a positive G2 form (checked)
import core137e as C
import alllevels146 as L
A = C.A; S2 = C.S2; R = S2.R
PHI0 = A.emb(3, False) @ REO - A.emb(2, True) @ OM
S2.PHI0 = PHI0; C.PHI0 = PHI0; S2._cache.clear()
f0, D1, Hh, errs = S2.theta_derivs()
L._D1 = D1
def link_ops(V, kmax=5):
    b = {k: FL.homH_kron(V, k) for k in range(kmax + 1)}
    d = {k: FL.dmat(V, k, b[k], b[k + 1]) for k in range(kmax)}
    return b, d
def prog(m): print(time.strftime("%H:%M:%S"), m, flush=True)
res = {"originator": "Shawn Dykes"}
# ---- C1: geometry/G2 algebra
om2 = G.ext.wedge_form(OM, 2, 2) @ OM
psiKL = -A.emb(3, True) @ IMO - A.emb(4, False) @ om2 / 2
star3 = np.array([A.hodge(np.eye(35)[i], 3, np.eye(7)) for i in range(35)]).T
ev = np.round(np.linalg.eigvals(np.linalg.solve(star3, D1)).real, 4); vals, cnt = np.unique(ev, return_counts=True)
types = {float(v): int(c) for v, c in zip(vals, cnt)}
e1, e2 = float(np.abs(f0 - psiKL).max()), float(np.abs(f0 + psiKL).max())
res["C1"] = dict(Theta_minus_psiKL=e1, Theta_plus_psiKL=e2, theta_prime_types=types, step_differences=errs,
                 pass_=bool(min(e1, e2) < 1e-10 and max(errs) < 1e-5 and types in ({1.3333: 1, 1.0: 7, -1.0: 27}, {-1.3333: 1, -1.0: 7, 1.0: 27})))
prog(f"C1 {res['C1']}")
# ---- the triplet
Vs, Ahs, v0s, fo = [], [], [], []
for lab in ((2, 0, 0), (0, 2, 0), (0, 0, 2)):
    V, cas = S.irrep(*lab, G); b, d = link_ops(V); Ah = S2.mode(V, b, d, 1.0)
    j = lab.index(2)
    blkgen = [S.blk(*[(S.tau[2] if i == j else np.zeros((2, 2), complex)) for i in range(3)])][0]
    Nn = R.null(V["f"](blkgen)); assert Nn.shape[1] == 1
    fo.append(S2.first_order_checks(V, b, d, 1.0, Ah)); Vs.append(V); Ahs.append(Ah); v0s.append(Nn[:, 0])
    prog(f"mode {lab}: first-order {fo[-1]}")
res["C0"] = dict(first_order=fo, pass_=all(x["pass_"] for x in fo))
dV = 9
Atot = np.hstack(Ahs); v0 = np.concatenate(v0s)
ftot = lambda X: np.block([[Vs[i]["f"](X) if i == k else np.zeros((3, 3), complex) for k in range(3)] for i in range(3)])
tens_f = lambda X: np.kron(ftot(X), np.eye(dV)) + np.kron(np.eye(dV), ftot(X))
# ---- second order: decompose V(x)V by the three su(2) Casimirs
def casimir_op(j):
    mats = []
    for t in S.tau:
        X = S.blk(*[(t / 2 if i == j else np.zeros((2, 2), complex)) for i in range(3)]); mats.append(tens_f(X))
    return -sum(M @ M for M in mats)
Cs = [casimir_op(j) for j in range(3)]
Hm = Cs[0] * 1.0 + Cs[1] * math.pi + Cs[2] * math.e; Hm = (Hm + Hm.conj().T) / 2
w_, U_ = np.linalg.eigh(Hm)
groups = {}
for i, val in enumerate(w_): groups.setdefault(round(val, 5), []).append(i)
Q = np.einsum('kab,ai,bj->kij', Hh, Atot, Atot, optimize=True).reshape(35, dV * dV)
w = np.kron(v0, v0); covered = 0.0; so = {}; rng = np.random.default_rng(0)
Pa, Pb = A.split(4)
for val, idx in groups.items():
    Sb = U_[:, idx]; u = Sb.conj().T @ w; covered += float(np.linalg.norm(u) ** 2)
    abc = []
    for j in range(3):
        cj = np.real(np.trace(Sb.conj().T @ Cs[j] @ Sb)) / Sb.shape[1]; abc.append(int(round(math.sqrt(1 + 4 * cj) - 1)))
    lab = tuple(abc)
    if np.linalg.norm(u) < 1e-10: continue
    U = FL.rep_from(tens_f, Sb); bU, dU = link_ops(U)
    QU = Q @ Sb; s3, r3 = S2.proj(bU[3], Pa @ QU); s4, r4 = S2.proj(bU[4], Pb @ QU)
    n2, n3, n4 = len(bU[2]), len(bU[3]), len(bU[4]); lam2 = 2.0
    D3 = S2.d_cone(dU, 3, lam2, n2, n3); D4 = S2.d_cone(dU, 4, lam2, n3, n4); Tp = S2.theta_prime_hom(bU, D1)
    M = np.vstack([D3, D4 @ Tp]); rhs = np.concatenate([np.zeros(D3.shape[0]), -0.5 * D4 @ np.concatenate([s3, s4])])
    r1, r2 = S2.solvable(M, rhs)
    teeth = [S2.solvable(M, np.concatenate([np.zeros(D3.shape[0]), -0.5 * D4 @ (rng.normal(size=n3 + n4) + 1j * rng.normal(size=n3 + n4))]))[0] for _ in range(3)]
    rec = dict(dim=U["dim"], u_norm=float(np.linalg.norm(u)), source_norm=float(np.linalg.norm(rhs)), equivariance_residual=max(r3, r4),
               residual_lstsq=r1, residual_leftnull=r2, random_source_residuals=teeth)
    if r1 > 1e-8 or r2 > 1e-8:
        Mp = np.vstack([S2.d_cone_dlam(dU, 3, n2, n3), S2.d_cone_dlam(dU, 4, n3, n4) @ Tp])
        big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
        rec["log_residual_lstsq"], rec["log_residual_leftnull"] = S2.solvable(big, np.concatenate([rhs, np.zeros_like(rhs)]))
    so[str(lab)] = rec; prog(f"level2 sector {lab}: {rec}")
res["level2"] = dict(sectors=so, v0v0_covered=covered, homogeneous_solvable=S2.ok(so), log_solvable=S2.logok(so),
                     two_ways_agree=all((r["residual_lstsq"] < 1e-8) == (r["residual_leftnull"] < 1e-8) for r in so.values()),
                     random_sources_can_fail=any(min(r["random_source_residuals"]) > 1e-6 for r in so.values()))
prog(f"level2 summary {json.dumps({k: v for k, v in res['level2'].items() if k != 'sectors'})}")
json.dump(res, open(os.path.join(HERE, "results166.json"), "w"), indent=1, default=str)
# ---- H test on all sectors reached by V^(x)k, k<=4 : a,b,c even, a+b+c<=8
sec = {}
labs = [(a, b, c) for a in range(0, 9, 2) for b in range(0, 9, 2) for c in range(0, 9, 2) if a + b + c <= 8]
labs.sort(key=lambda t: (sum(t), t))
for lab in labs:
    srt = tuple(sorted(lab, reverse=True))
    if len(sys.argv) > 1 and sys.argv[1] == "sorted" and lab != srt: continue
    V, cas = S.irrep(*lab, G); b, d = link_ops(V)
    op = dict(pq=lab, b=b, d=d, cas=cas, dim=V["dim"], swap=None)
    t = time.time()
    try: r = L.sector_check(op, rates_int=range(1, 7))
    except Exception as ex:
        sec[str(lab)] = dict(error=repr(ex), n=[len(b[k]) for k in range(5)]); prog(f"sector {lab} dim {V['dim']}: no equivariant data / degenerate ({ex!r}); homT dims {[len(b[k]) for k in range(5)]}"); continue
    sec[str(lab)] = r
    exc = {k: v["excess"] for k, v in r["rates"].items() if "excess" in v and v["excess"]}
    ms = {k: v["m"] for k, v in r["rates"].items() if "m" in v and v["m"]}
    kern = {k: (v["kernel"], r["rates"][str(float(k) + 0.37)]["kernel"]) for k, v in r["rates"].items() if "excess" in v}
    jump = {k: kv for k, kv in kern.items() if kv[0] != kv[1]}
    prog(f"sector {lab} cas {cas:.0f} dim {V['dim']}: N2={r['N2_residual']:.1e} Tproj={r['T_proj_residual']:.1e} H_i={r['H_i']} H_ii={r['H_ii']} grey={r['grey']} rankY={r['generic_rankY']} excess={exc} m={ms} kernel_(int,generic)_JUMPS={jump} ({time.time()-t:.0f}s)")
    res["sectors"] = sec; json.dump(res, open(os.path.join(HERE, "results166.json"), "w"), indent=1, default=str)
prog("done")
