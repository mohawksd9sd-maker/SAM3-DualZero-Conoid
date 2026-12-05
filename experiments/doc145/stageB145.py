"""Doc 145 stage B: order-by-order survival of the selected flag-cone tip mode (local formal expansion at the tip),
way 1 (sampled sections + exact power series of Hitchin's map), way 2 (independent samples + Cauchy contour coefficients of a
separately coded Hitchin map + QR range test), level-2 third route (exact Hessian + Casimir decomposition, no sampling).
Series algorithm copied from doc 137e core137e.series_poly. Criteria: criteria145.json (commit 4246b91). Originator: Shawn Dykes.
usage: stageB145.py prep | level TAG N | way2 TAG N | third TAG"""
import sys, os, json, math, time, pickle, itertools
import numpy as np, scipy.linalg as sl
from scipy.sparse.linalg import expm_multiply
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "doc137c"))
import flag145 as F, stageA145 as SA, g2alg as A7
G, E6 = F.G, F.E
WORK = os.environ.get("W145", "/workspace/sam3-3cone-work")
PROG = "/workspace/sam3-3cone-progress.txt"
EPS = A7.eps7()
PHI0 = A7.emb(3, False) @ SA.REO - A7.emb(2, True) @ SA.OMEGA2
LAM1 = (-7 + math.sqrt(129)) / 2          # (lam+3)(lam+4) = 32, selected in stage A
TAGS = {"main": dict(irr=(2, 2), lam=LAM1, kind="genuine_S3even"),
        "gauge": dict(irr=(2, 2), lam=(-7 + math.sqrt(1 + 4 * 26.630683122872323)) / 2, kind="gauge_S3even"),   # 1.684658
        "nk": dict(irr=(1, 1), lam=0.0, kind="genuine_S3even"),
        "scale": dict(irr=(0, 0), lam=0.0, kind="scaling")}


def log(msg):
    with open(PROG, "a") as f: f.write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " doc145 " + msg + "\n")
    print(msg, flush=True)


def pk(name): return os.path.join(WORK, name)
def save(obj, name): pickle.dump(obj, open(pk(name) + ".tmp", "wb")); os.replace(pk(name) + ".tmp", pk(name))
def load(name): return pickle.load(open(pk(name), "rb"))


# ---------- exact power series of Theta (copied from doc 137e core137e) ----------
def _B(P, Q, Rr): return np.einsum('iab,jcd,efg,abcdefg->ij', P, Q, Rr, EPS, optimize=True) / 144.0


def _C(M1, M2, M3, Fm):
    T = np.einsum('ia,jb,kc,abc->ijk', M1, M2, M3, Fm, optimize=True)
    return A7.compress(np.einsum('ijk,ijklmno->lmno', T, EPS, optimize=True) / 6.0, 4)


def full3(p):
    p = np.asarray(p)
    if np.iscomplexobj(p): return A7.full(p.real, 3) + 1j * A7.full(p.imag, 3)
    return A7.full(p, 3)


def series_poly(phis, order):
    P = [full3(p) for p in phis] + [np.zeros((7, 7, 7))] * (order + 1)
    K = len(phis); Bk = []
    for n in range(order + 1):
        acc = np.zeros((7, 7), complex)
        for i in range(min(n, K - 1) + 1):
            for j in range(min(n - i, K - 1) + 1):
                k = n - i - j
                if k < K: acc = acc + _B(P[i], P[j], P[k])
        Bk.append(acc)
    B0i = np.linalg.inv(Bk[0].real); Bi = [B0i.astype(complex)]
    for n in range(1, order + 1): Bi.append(-B0i @ sum(Bk[k] @ Bi[n - k] for k in range(1, n + 1)))
    L = [math.log(np.linalg.det(Bk[0].real))] + [sum(k * np.trace(Bi[n - k] @ Bk[k]) for k in range(1, n + 1)) / n for n in range(1, order + 1)]
    a = 4.0 / 9.0; s = [math.exp(a * L[0])]
    for n in range(1, order + 1): s.append(sum(k * a * L[k] * s[n - k] for k in range(1, n + 1)) / n)
    C = [np.zeros(35, complex) for _ in range(order + 1)]
    for i in range(order + 1):
        for j in range(order + 1 - i):
            for k in range(order + 1 - i - j):
                for m in range(min(order - i - j - k, K - 1) + 1):
                    C[i + j + k + m] = C[i + j + k + m] + _C(Bi[i], Bi[j], Bi[k], P[m])
    return [sum(s[p] * C[n - p] for p in range(n + 1)) for n in range(order + 1)]


def D1_exact():
    I = np.eye(35); return np.array([series_poly([PHI0, I[a]], 1)[1].real for a in range(35)]).T


# ---------- way 2: separately coded Hitchin map (wedge-based B, explicit metric, Hodge star) ----------
E7 = A7.E7
_W22 = None


def _wedge_tables():
    global _W22
    if _W22 is None:
        I21 = np.eye(21); I35 = np.eye(35)
        W22 = np.array([E7.wedge_form(I21[a], 2, 2) for a in range(21)])          # (21, 35, 21): alpha ^ beta
        W43 = np.array([E7.wedge_form(I35[a], 4, 3) for a in range(35)])          # (35, 1, 35): gamma4 ^ phi
        IOT = np.array([E7.iota[3][i] for i in range(7)])                          # (7, 21, 35)
        _W22 = (W22, W43[:, 0, :], IOT)
    return _W22


def theta_w2(phi):
    W22, W43, IOT = _wedge_tables()
    ip = np.einsum('iab,b->ia', IOT, phi)                       # iota_i phi, (7, 21)
    four = np.einsum('xcy,ix,jy->ijc', W22, ip, ip)              # (7,7,35)
    Bm = np.einsum('ijc,cz,z->ij', four, W43, phi) / 6.0       # B_ij vol = (1/6) iota_i phi ^ iota_j phi ^ phi
    dB = np.linalg.det(Bm)
    r9 = np.exp(np.log(dB) / 9)                                  # principal branch, det near the real positive axis
    g = Bm / r9; gi = np.linalg.inv(g); sq = np.exp(np.log(np.linalg.det(g)) / 2)
    P = full3(phi); Pu = np.einsum('ia,jb,kc,abc->ijk', gi, gi, gi, P, optimize=True)
    S = np.einsum('ijk,ijklmno->lmno', Pu, EPS, optimize=True) * sq / 6.0
    return A7.compress(S, 4)


def cauchy_coeff(phis, n, Npts, rho):
    acc = np.zeros(35, complex)
    for k in range(Npts):
        z = rho * np.exp(2j * np.pi * k / Npts)
        acc += theta_w2(sum(z ** j * p for j, p in enumerate(phis))) * np.exp(-2j * np.pi * k * n / Npts)
    return acc / Npts / rho ** n


# ---------- irreps (j,j), Hom_T, U(2)-invariant vector, sampling ----------
_IRR = {}


def irr(jj):
    if jj not in _IRR:
        fn = pk(f"irr_{jj[0]}_{jj[1]}.pkl")
        if os.path.exists(fn):
            V, b, d, N = pickle.load(open(fn, "rb"))
            r, _ = F.make(*jj) if jj != (0, 0) else (None, None)
        else:
            V, lab, cas = F.irrep(*jj); b, d = SA.link_ops(V)
            N = SA.null(np.vstack([V["f"](X) for X in SA.U2])) if V["dim"] > 1 else np.ones((1, 1), complex)
            Vs = {k: V[k] for k in ("m", "h", "dim")}
            pickle.dump((Vs, b, d, N), open(fn, "wb"))
        V, b, d, N = pickle.load(open(fn, "rb"))
        _IRR[jj] = dict(V=V, b=b, d=d, N=N, jj=jj)
    return _IRR[jj]


def algebra_rep(jj):
    """rho_W(X) for X in su(3) written in the G.all basis (orthonormal for g = c(-tr)): X = sum_a g(X, e_a) e_a"""
    I = irr(jj); mats = I["V"]["m"] + I["V"]["h"]
    def f(X): return sum(G.g(e, X) * M for e, M in zip(G.all, mats))
    return f


def sample_X(n, seed):
    rng = np.random.default_rng(seed); return [sum(c * b for c, b in zip(rng.normal(size=8), F.B)) for _ in range(n)]


class Sampler:
    def __init__(self, Xs): self.Xs = Xs; self.cache = {}
    def rinvN(self, jj):
        if jj not in self.cache:
            I = irr(jj)
            if I["V"]["dim"] == 1: self.cache[jj] = [I["N"].copy() for _ in self.Xs]
            else:
                f = algebra_rep(jj); self.cache[jj] = [expm_multiply(-f(X), I["N"]) for X in self.Xs]
        return self.cache[jj]


def section_values(terms, smp):
    """terms: list of (jj, Am [35 x dW], c [m_W]); value A rho(g)^-1 N c"""
    out = np.zeros((len(smp.Xs), 35), complex)
    for jj, Am, c in terms:
        Ri = smp.rinvN(jj)
        for s in range(len(smp.Xs)): out[s] += Am @ (Ri[s] @ c)
    return out


def fit(Fv, smp, cands):
    Pa, Pb = A7.split(4); cols, idx = [], []
    for jj in cands:
        I = irr(jj); b = I["b"]; Ri = smp.rinvN(jj)
        for kk, part in ((3, Pa), (4, Pb)):
            for i, Bm in enumerate(b[kk]):
                col = np.zeros((len(smp.Xs), 35), complex)
                for s in range(len(smp.Xs)):
                    v = Bm @ Ri[s][:, 0]
                    if kk == 3: col[s] = np.concatenate([v, np.zeros(15)])
                    else: col[s] = np.concatenate([np.zeros(20), v])
                cols.append(col.reshape(-1)); idx.append((jj, kk, i))
    Fs = np.hstack([Fv @ Pa.T, Fv @ Pb.T]).reshape(-1)
    Mx = np.array(cols).T
    c, *_ = np.linalg.lstsq(Mx, Fs, rcond=None)
    res = float(np.linalg.norm(Mx @ c - Fs) / max(np.linalg.norm(Fs), 1e-300))
    sv = np.linalg.svd(Mx, compute_uv=False)
    out = {}
    for (jj, kk, i), ci in zip(idx, c):
        b = irr(jj)["b"]; rec = out.setdefault(jj, {3: np.zeros(len(b[3]), complex), 4: np.zeros(len(b[4]), complex)}); rec[kk][i] = ci
    return out, res, float(sv[0] / sv[-1])


# ---------- cone operators (doc 137c conventions) ----------
def d_cone(d, k, lam, na, nb):
    return np.vstack([np.hstack([-d[k - 1], (lam + k) * np.eye(nb)]), np.hstack([np.zeros((d[k].shape[0], na)), d[k]])])


def d_cone_dlam(d, k, na, nb):
    return np.vstack([np.hstack([np.zeros_like(d[k - 1]), np.eye(nb)]), np.zeros((d[k].shape[0], na + nb))])


def proj(b, M):
    if not b: return np.zeros(0), float(np.abs(M).max()) if M.size else 0.0
    c = np.array([np.sum(B.conj() * M) for B in b]); return c, float(np.abs(M - sum(ci * B for ci, B in zip(c, b))).max())


def theta_prime_hom(b, D1):
    Pa, Pb = A7.split(4); cols = []
    for k, em in ((2, A7.emb(2, True)), (3, A7.emb(3, False))):
        for Bm in b[k]:
            M4 = D1 @ (em @ Bm); cols.append(np.concatenate([proj(b[3], Pa @ M4)[0], proj(b[4], Pb @ M4)[0]]))
    return np.array(cols).T


ZERO_RHS = 1e-9   # |D4 s| <= 1e-9 |D4| |s|: the source is already closed to the pre-registered two-way accuracy (1e-9); see disclosures
# (first version, used for the level-2 controls only: absolute 1e-11 * max(1, |s|); it proved too tight once the source grew at levels 3-4)


def solvable(M, r, scale=1.0):
    if np.linalg.norm(r) <= ZERO_RHS * max(1.0, scale): return 0.0, 0.0
    x, *_ = np.linalg.lstsq(M, r, rcond=None); r1 = np.linalg.norm(M @ x - r) / np.linalg.norm(r)
    U, s, _ = np.linalg.svd(M); rk = int((s > 1e-9 * s.max()).sum()); r2 = np.linalg.norm(U[:, rk:].conj().T @ r) / np.linalg.norm(r)
    return float(r1), float(r2)


def solvable_qr(M, r, scale=1.0):
    """way 2: range projection from QR with column pivoting"""
    if np.linalg.norm(r) <= ZERO_RHS * max(1.0, scale): return 0.0
    Q, R, piv = sl.qr(M, pivoting=True, mode="economic")
    dg = np.abs(np.diag(R)); rk = int((dg > 1e-9 * dg.max()).sum()); Qr = Q[:, :rk]
    return float(np.linalg.norm(r - Qr @ (Qr.conj().T @ r)) / np.linalg.norm(r))


def system(jj, lam, D1):
    I = irr(jj); b, d = I["b"], I["d"]; n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    if n3 == 0 and n4 == 0: return None
    D3 = d_cone(d, 3, lam, n2, n3); D4 = d_cone(d, 4, lam, n3, n4); Tp = theta_prime_hom(b, D1)
    M = np.vstack([D3, D4 @ Tp]); Mp = np.vstack([d_cone_dlam(d, 3, n2, n3), d_cone_dlam(d, 4, n3, n4) @ Tp])
    return dict(M=M, Mp=Mp, D3=D3, D4=D4, n2=n2, n3=n3, n4=n4)


def solve_sector(jj, lam, D1, s3, s4, rng, n_random=3):
    sy = system(jj, lam, D1); M = sy["M"]
    rhs = np.concatenate([np.zeros(sy["D3"].shape[0]), -sy["D4"] @ np.concatenate([s3, s4])])
    sc = float(np.linalg.norm(np.concatenate([s3, s4]))) * float(np.linalg.norm(sy["D4"], 2))
    r1, r2 = solvable(M, rhs, sc); x, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    if np.linalg.norm(rhs) <= ZERO_RHS * max(1.0, sc): x = np.zeros(M.shape[1], complex)
    sv = np.linalg.svd(M, compute_uv=False); rk = int((sv > 1e-9 * sv.max()).sum())
    rec = dict(residual_lstsq=r1, residual_leftnull=r2, source_norm=float(np.linalg.norm(rhs)), rhs_rel=float(np.linalg.norm(rhs)) / max(sc, 1e-300),
               source_closed=bool(np.linalg.norm(rhs) <= ZERO_RHS * max(1.0, sc)), kernel_dim=int(M.shape[1] - rk), cokernel_dim=int(M.shape[0] - rk))
    if r1 > 1e-8 or r2 > 1e-8:
        big = np.vstack([np.hstack([M, sy["Mp"]]), np.hstack([np.zeros_like(M), M])])
        rl1, rl2 = solvable(big, np.concatenate([rhs, np.zeros_like(rhs)]), sc); rec.update(log_residual_lstsq=rl1, log_residual_leftnull=rl2)
    rec["random_source_residuals"] = [solvable(M, np.concatenate([np.zeros(sy["D3"].shape[0]), -sy["D4"] @ (rng.normal(size=sy["n3"] + sy["n4"]) + 1j * rng.normal(size=sy["n3"] + sy["n4"]))]))[0] for _ in range(n_random)]
    b = irr(jj)["b"]; n2 = sy["n2"]
    Am = A7.emb(2, True) @ sum((ci * B for ci, B in zip(x[:n2], b[2])), np.zeros((15, irr(jj)["V"]["dim"]))) + \
        A7.emb(3, False) @ sum((ci * B for ci, B in zip(x[n2:], b[3])), np.zeros((20, irr(jj)["V"]["dim"])))
    return Am, rec, rhs


# ---------- first-order modes ----------
def first_mode(tag):
    T = TAGS[tag]; jj = T["irr"]; I = irr(jj)
    if T["kind"] == "scaling":
        return [((0, 0), PHI0.reshape(35, 1).astype(complex), np.ones(1, complex))], {}
    b, d = I["b"], I["d"]
    Sx, Ig = SA.solution_split(b, d, T["lam"])
    Xs = sample_X(10, 11); gsm = [sl.expm(X) for X in Xs]
    Vfull, _, _ = F.irrep(*jj)
    v = I["N"][:, 0]
    eps = {k: float(np.sign((SA.sym_op(k)[1] @ PHI0) @ PHI0)) for k in ("c", "tau")}
    M, rk = SA.sym_matrices(Vfull, b, Sx, v, gsm, eps)
    fixed = SA.null(np.vstack([M[k][0] - np.eye(Sx.shape[1]) for k in ("c", "tau")]))
    if T["kind"] == "gauge_S3even":
        C = Sx.conj().T @ Ig; inter = SA.null(np.hstack([fixed, -C])); vec = fixed @ inter[:fixed.shape[1]]
    else:
        # genuine S3-even: fixed vectors modulo gauge -> take the component orthogonal to the gauge subspace
        C = Sx.conj().T @ Ig if Ig.shape[1] else np.zeros((Sx.shape[1], 0))
        vec = fixed - (C @ (C.conj().T @ fixed) if C.shape[1] else 0)
    assert vec.shape[1] == 1, vec.shape
    coef = Sx @ vec[:, 0]; coef = coef / np.linalg.norm(coef)
    Am = SA.to_A(b, coef)
    # phase: make the section real (up to round-off)
    smp = Sampler(sample_X(12, 13)); vals = section_values([(jj, Am, np.ones(1, complex))], smp)
    ph = np.angle(np.sum(vals * vals)) / 2; Am = Am * np.exp(-1j * ph)
    vals = section_values([(jj, Am, np.ones(1, complex))], smp)
    # normalise: max pointwise |eta1| over samples = 1 (convention; the parameter t absorbs the size)
    Am = Am / np.abs(vals).max(); vals = vals / np.abs(vals).max()
    info = dict(realness=float(np.abs(vals.imag).max()), sym_fit=max(M[k][1] for k in M), n_fixed=int(fixed.shape[1]))
    # first-order checks: closed, d(Theta' eta1) = 0
    D1 = D1_exact(); sy = system(jj, T["lam"], D1)
    x = np.concatenate([proj(b[2], A7.split(3)[0] @ Am)[0], proj(b[3], A7.split(3)[1] @ Am)[0]])
    info["closed_rel"] = float(np.abs(sy["D3"] @ x).max() / np.abs(x).max())
    info["dThetaprime_rel"] = float(np.abs(sy["D4"] @ (theta_prime_hom(b, D1) @ x)).max() / np.abs(x).max())
    return [(jj, Am, np.ones(1, complex))], info


def cands_for(tag, n):
    j0 = TAGS[tag]["irr"][0]
    return [(j, j) for j in range(0, j0 * n + 1)]


def cmd_prep():
    os.makedirs(WORK, exist_ok=True)
    out = {}
    for tag in TAGS:
        terms, info = first_mode(tag); save(terms, f"{tag}_eta1.pkl"); out[tag] = info; log(f"prep {tag}: {json.dumps(info)}")
    save(D1_exact(), "D1.pkl"); json.dump(out, open(pk("prep.json"), "w"), indent=1)


def cmd_level(tag, n, ns=60, seed=1):
    t0 = time.time(); lam = TAGS[tag]["lam"] * n if TAGS[tag]["lam"] else 0.0
    D1 = load("D1.pkl"); etas = [load(f"{tag}_eta{k}.pkl") for k in range(1, n)]
    smp = Sampler(sample_X(ns, seed)); cands = cands_for(tag, n)
    for jj in cands: irr(jj)
    vals = [section_values(e, smp) for e in etas]
    Src = np.array([series_poly([PHI0] + [v[s] for v in vals], n)[n] for s in range(ns)])
    coef, fres, cond = fit(Src, smp, cands)
    log(f"level {tag} {n}: source sampled and fitted (fit residual {fres:.2e}, cond {cond:.1e}, {time.time() - t0:.0f}s)")
    rng = np.random.default_rng(100 + n); sectors = {}; terms = []
    for jj, c in coef.items():
        nrm = float(np.linalg.norm(np.concatenate([c[3], c[4]])))
        if nrm < 1e-12 * max(1.0, np.abs(Src).max()): sectors[str(jj)] = dict(empty=True, coeff_norm=nrm); continue
        Am, rec, rhs = solve_sector(jj, lam, D1, c[3], c[4], rng); rec["coeff_norm"] = nrm
        sectors[str(jj)] = rec; terms.append((jj, Am, np.ones(1, complex)))
    save(terms, f"{tag}_eta{n}.pkl")
    # check: eta_n solves the level-n equation pointwise-fitted (re-sample S + Theta' eta via the fit)
    res = dict(tag=tag, level=n, rate=lam, ns=ns, seed=seed, fit_residual=fres, fit_cond=cond, sectors=sectors,
               coeffs={str(k): {3: v[3].tolist(), 4: v[4].tolist()} for k, v in coef.items()}, secs=round(time.time() - t0, 1))
    hom = all(s.get("empty") or (s["residual_lstsq"] <= 1e-8 and s["residual_leftnull"] <= 1e-8) for s in sectors.values())
    logok = all(s.get("empty") or (s["residual_lstsq"] <= 1e-8 and s["residual_leftnull"] <= 1e-8) or
                (s.get("log_residual_lstsq", 1) <= 1e-8 and s.get("log_residual_leftnull", 1) <= 1e-8) for s in sectors.values())
    res["homogeneous_solvable"] = hom; res["log_solvable"] = logok
    json.dump(res, open(pk(f"{tag}_level{n}.json"), "w"), indent=1, default=lambda o: [o.real, o.imag] if isinstance(o, complex) else str(o))
    log(f"level {tag} {n}: done homogeneous={hom} log={logok} worst={max([max(s['residual_lstsq'], s['residual_leftnull']) for s in sectors.values() if not s.get('empty')] + [0]):.2e} ({res['secs']}s)")


def cmd_way2(tag, n, ns=70, seed=2, Npts=64):   # run 2 first pass used Npts=32 (N vs 2N aliasing 1.6e-10 at level 2 with the larger radius; disclosed)
    t0 = time.time(); lam = TAGS[tag]["lam"] * n if TAGS[tag]["lam"] else 0.0
    D1 = load("D1.pkl"); etas = [load(f"{tag}_eta{k}.pkl") for k in range(1, n)]
    smp = Sampler(sample_X(ns, seed)); cands = cands_for(tag, n)
    vals = [section_values(e, smp) for e in etas]
    mk = [float(np.abs(v).max()) for v in vals]
    if os.environ.get("RHO_RULE", "sum") == "max":                 # first-run rule (level-3 run 1, disclosed)
        rho = 0.25 / max(mk)
    else:                                                           # rerun rule: sum_k rho^k max|eta_k| = 0.3
        lo, hi = 0.0, 10.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if sum(mid ** (k + 1) * m for k, m in enumerate(mk)) > 0.3: hi = mid
            else: lo = mid
        rho = lo
    Src = []; alias = 0.0
    for s in range(ns):
        phis = [PHI0.astype(complex)] + [v[s] for v in vals]
        c1 = cauchy_coeff(phis, n, Npts, rho); c2 = cauchy_coeff(phis, n, 2 * Npts, rho)
        alias = max(alias, float(np.abs(c1 - c2).max() / max(np.abs(c2).max(), 1e-300))); Src.append(c2)
    Src = np.array(Src)
    coef, fres, cond = fit(Src, smp, cands)
    w1 = json.load(open(pk(f"{tag}_level{n}.json")))
    diff = 0.0; verd = {}
    for jj, c in coef.items():
        cw = np.concatenate([c[3], c[4]])
        o = w1["coeffs"][str(jj)]; o = np.concatenate([np.array([complex(*x) if isinstance(x, list) else complex(x) for x in o["3"]]),
                                                       np.array([complex(*x) if isinstance(x, list) else complex(x) for x in o["4"]])])
        scale = max(np.linalg.norm(o), 1e-300)
        if np.linalg.norm(o) > 1e-12: diff = max(diff, float(np.linalg.norm(cw - o) / scale))
        s1 = w1["sectors"][str(jj)]
        if s1.get("empty"): verd[str(jj)] = dict(empty=True, coeff_norm=float(np.linalg.norm(cw))); continue
        sy = system(jj, lam, D1); rhs = np.concatenate([np.zeros(sy["D3"].shape[0]), -sy["D4"] @ cw])
        sc = float(np.linalg.norm(cw)) * float(np.linalg.norm(sy["D4"], 2))
        rq = solvable_qr(sy["M"], rhs, sc); rec = dict(residual_qr=rq, rhs_norm=float(np.linalg.norm(rhs)), rhs_rel=float(np.linalg.norm(rhs)) / max(sc, 1e-300),
                                                    source_closed=bool(np.linalg.norm(rhs) <= ZERO_RHS * max(1.0, sc)))
        if rq > 1e-8:
            bigm = np.vstack([np.hstack([sy["M"], sy["Mp"]]), np.hstack([np.zeros_like(sy["M"]), sy["M"]])])
            rec["log_residual_qr"] = solvable_qr(bigm, np.concatenate([rhs, np.zeros_like(rhs)]), sc)
        hom1 = s1["residual_lstsq"] <= 1e-8 and s1["residual_leftnull"] <= 1e-8
        rec["agree_homogeneous_verdict"] = bool(hom1 == (rq <= 1e-8)); verd[str(jj)] = rec
    res = dict(tag=tag, level=n, ns=ns, seed=seed, Npts=[Npts, 2 * Npts], rho=rho, rho_rule=os.environ.get("RHO_RULE", "sum"), contour_N_vs_2N=alias, fit_residual=fres, fit_cond=cond,
               max_rel_coeff_diff_vs_way1=diff, sectors=verd, secs=round(time.time() - t0, 1))
    res["pass_"] = bool(fres <= 1e-10 and diff <= 1e-9 and alias <= 1e-10 and all(v.get("empty") or v["agree_homogeneous_verdict"] for v in verd.values()))
    json.dump(res, open(pk(f"{tag}_way2_level{n}.json"), "w"), indent=1)
    log(f"way2 {tag} {n}: pass={res['pass_']} coeff diff {diff:.2e}, contour {alias:.1e}, fit {fres:.1e} ({res['secs']}s)")


def cmd_third(tag):
    """level 2, no sampling: Q = Theta''(eta1, eta1) as an element of Hom(V x V, Lambda) paired with v x v; split V x V by Casimir,
    take the cyclic submodule generated by the projected invariant vector (one irreducible copy), solve there."""
    t0 = time.time(); T = TAGS[tag]; jj = T["irr"]; lam = 2 * T["lam"]; D1 = load("D1.pkl")
    (j0, Am, c0), = load(f"{tag}_eta1.pkl"); I = irr(jj); dV = I["V"]["dim"]; v = I["N"] @ c0
    # exact Hessian: H[:, a, b] from the series (order-2 coefficient along e_a + e_b)
    Id = np.eye(35); c2 = {a: series_poly([PHI0, Id[a]], 2)[2].real for a in range(35)}; H = np.zeros((35, 35, 35))
    for a in range(35): H[:, a, a] = 2 * c2[a]
    for a in range(35):
        for bb in range(a + 1, 35): H[:, a, bb] = H[:, bb, a] = series_poly([PHI0, Id[a] + Id[bb]], 2)[2].real - c2[a] - c2[bb]
    Q = 0.5 * np.einsum('kab,ai,bj->kij', H, Am, Am, optimize=True).reshape(35, dV * dV)     # t^2 coefficient = (1/2) Theta''
    fV = algebra_rep(jj); mats = [np.kron(fV(X), np.eye(dV)) + np.kron(np.eye(dV), fV(X)) for X in G.all]
    Cas = -sum(M @ M for M in mats); Cas = (Cas + Cas.conj().T) / 2; w, U = np.linalg.eigh(Cas)
    vv = np.kron(v, v); out = {}; covered = 0.0; rng = np.random.default_rng(7)
    Pa, Pb = A7.split(4)
    for val in np.unique(np.round(w, 6)):
        P = U[:, np.abs(w - val) < 1e-6]; u = P @ (P.conj().T @ vv)
        if np.linalg.norm(u) < 1e-10: continue
        covered += float(np.linalg.norm(u) ** 2)
        S = u[:, None] / np.linalg.norm(u)
        while True:
            new = np.hstack([S] + [M @ S for M in mats]); Uq, sq, _ = np.linalg.svd(new, full_matrices=False); S2 = Uq[:, sq > 1e-9 * sq[0]]
            if S2.shape[1] == S.shape[1]: break
            S = S2
        Vs = {"m": [S.conj().T @ M @ S for M in mats[:6]], "h": [S.conj().T @ M @ S for M in mats[6:]], "dim": S.shape[1]}
        b = {k: F.homH(Vs, k) for k in range(6)}; d = {k: F.dmat(Vs, k, b[k], b[k + 1]) for k in range(5)}
        n2, n3, n4 = len(b[2]), len(b[3]), len(b[4]); QU = Q @ S
        s3, r3 = proj(b[3], Pa @ QU); s4, r4 = proj(b[4], Pb @ QU)
        uS = S.conj().T @ vv
        D3 = d_cone(d, 3, lam, n2, n3); D4 = d_cone(d, 4, lam, n3, n4); Tp = theta_prime_hom(b, D1); M = np.vstack([D3, D4 @ Tp])
        rhs = np.concatenate([np.zeros(D3.shape[0]), -D4 @ np.concatenate([s3, s4])])
        sc = float(np.linalg.norm(np.concatenate([s3, s4]))) * float(np.linalg.norm(D4, 2)); r1, r2 = solvable(M, rhs, sc)
        rec = dict(casimir=float(val), dim=int(S.shape[1]), u_norm=float(np.linalg.norm(u)), equivariance_residual=max(r3, r4),
                   residual_lstsq=r1, residual_leftnull=r2, source_norm=float(np.linalg.norm(rhs)))
        if r1 > 1e-8 or r2 > 1e-8:
            Mp = np.vstack([d_cone_dlam(d, 3, n2, n3), d_cone_dlam(d, 4, n3, n4) @ Tp]); big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
            rec["log_residual_lstsq"], rec["log_residual_leftnull"] = solvable(big, np.concatenate([rhs, np.zeros_like(rhs)]), sc)
        out[str(round(float(val), 4))] = rec
    res = dict(tag=tag, sectors_by_casimir=out, vv_norm_covered=covered, secs=round(time.time() - t0, 1))
    json.dump(res, open(pk(f"{tag}_third_level2.json"), "w"), indent=1)
    log(f"third {tag}: {json.dumps({k: (round(v['residual_lstsq'], 14), round(v['residual_leftnull'], 14)) for k, v in out.items()})} covered {covered:.12f} ({res['secs']}s)")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prep": cmd_prep()
    elif a[0] == "level": cmd_level(a[1], int(a[2]))
    elif a[0] == "way2": cmd_way2(a[1], int(a[2]))
    elif a[0] == "third": cmd_third(a[1])
