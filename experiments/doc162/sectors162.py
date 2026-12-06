"""Doc 162 - build the p+q = 12 sectors of C(CP3) with a memory-lean highest-weight construction, then test doc 146's
completeness hypothesis H and the predicted order-13 resonance in (4,8), two ways, with controls.
Criteria: experiments/doc162/criteria162.json (commit 0b52ab6, pushed before any code). Originator: Shawn Dykes. Free, local."""
import sys, os, json, math, time, pickle, gc
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc146")); sys.path.insert(0, os.path.join(HERE, "..", "doc137e"))
import alllevels146 as AL
import stage137e as SE
C = SE.C; nk = C.nk; G = C.G; R = C.R; S2 = C.S2; A = C.A
WORK = os.environ.get("WORK162", "/workspace/sam3-13-work"); os.makedirs(WORK, exist_ok=True)
PROG = "/workspace/sam3-13-progress.txt"
AL.PROG = PROG
SECTORS = [(12, 0), (0, 12), (10, 2), (2, 10), (8, 4), (6, 6), (4, 8)]


def checkpoint(msg):
    open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " " + msg + "\n"); print(msg, flush=True)


def mem_avail_mb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable"): return int(line.split()[1]) // 1024
    return 10 ** 9


class MemoryGuard(Exception): pass
def guard(where, need=700):
    m = mem_avail_mb()
    if m < need: raise MemoryGuard(f"available memory {m} MB < {need} MB at {where}")


def weyl_dim(p, q): return (p + 1) * (q + 1) * (p + q + 2) * (p + 2 * q + 3) // 6
def casimir(p, q): return p * p + 4 * p + 2 * q * q + 6 * q + 2 * p * q


# coordinates of a 4x4 algebra element in the G.all basis
_GB = np.array([X.reshape(-1) for X in G.all]).T
def coeffs(X):
    c, *_ = np.linalg.lstsq(_GB, X.reshape(-1), rcond=None)
    assert np.linalg.norm(_GB @ c - X.reshape(-1)) < 1e-10 * max(1, np.linalg.norm(X))
    return c


GAPS = {}


def _orth_new(Y, S, n):
    """project Y off S[:, :n] twice, then orthonormal basis of what is left via the Gram matrix (relative cut 1e-8 on
    eigenvalues = 1e-4 on singular values); returns (basis, smallest kept sv, largest dropped sv)"""
    for _ in range(2):
        Y -= S[:, :n] @ (S[:, :n].conj().T @ Y)
    if Y.shape[1] == 0: return Y, None, None
    Gm = Y.conj().T @ Y; Gm = (Gm + Gm.conj().T) / 2
    ev, V = np.linalg.eigh(Gm); ev = np.clip(ev[::-1], 0, None); V = V[:, ::-1]
    sv = np.sqrt(ev); top = max(1.0, sv[0]); k = int(np.sum(sv > 1e-4 * top))  # Gram noise floor ~ sqrt(eps)*top ~ 1e-7*top; genuine sv seen >= 0.3*top
    if k == 0: return np.zeros((Y.shape[0], 0), complex), None, float(sv[0])
    U = Y @ (V[:, :k] / sv[:k])
    for _ in range(2):  # clean: re-project and re-orthonormalise
        U -= S[:, :n] @ (S[:, :n].conj().T @ U)
        Q, Rr = np.linalg.qr(U); U = Q
    return U, float(sv[k - 1]), (float(sv[k]) if k < len(sv) else 0.0)


def build_lean(p, q, chunk=192):
    """top piece of Sym^p C^4 (x) Sym^q V5 from the product highest-weight vector; each round applies all generators to
    the frontier and keeps the new directions with a cut relative to the round's largest singular value (as in
    SE.build_irrep); records the singular-value gap per round; returns the 10 representation matrices"""
    fs = SE.factors(p, q); kr = SE.KronRep(fs); D = kr.D; dW = weyl_dim(p, q)
    hws = [SE._hw_of(r, d) for r, d in fs]
    hw = hws[0][0] if len(hws) == 1 else np.kron(hws[0][0], hws[1][0])
    S = np.zeros((D, dW), complex); S[:, 0] = hw / np.linalg.norm(hw); n = 1; frontier = S[:, :1].copy()
    gaps = []
    while frontier.shape[1]:
        guard(f"build {p},{q} n={n}")
        Y = np.hstack([kr.apply(X, frontier) for X in G.all])
        frontier, kept, dropped = _orth_new(Y, S, n); del Y
        m = frontier.shape[1]; gaps.append((n, m, kept, dropped))
        if n + m > dW: raise RuntimeError(f"dimension overflow {n + m} > {dW}")
        S[:, n:n + m] = frontier; n += m
    assert n == dW, (n, dW)
    GAPS[(p, q)] = {"min_kept_sv": min(g[2] for g in gaps if g[2] is not None),
                    "max_dropped_sv": max(g[3] for g in gaps if g[3] is not None), "rounds": len(gaps)}
    print("gaps", GAPS[(p, q)], flush=True)
    mats = []
    for X in G.all:
        guard(f"rep matrices {p},{q}")
        Mx = np.zeros((dW, dW), complex)
        for c0 in range(0, dW, chunk):
            Mx[:, c0:c0 + chunk] = S.conj().T @ kr.apply(X, S[:, c0:c0 + chunk])
        mats.append(Mx)
    del S; gc.collect()
    return mats


def stage_build(p, q):
    fn = os.path.join(WORK, f"irr_{p}_{q}.pkl")
    if os.path.exists(fn): return
    t = time.time(); dW = weyl_dim(p, q)
    checkpoint(f"doc162 build ({p},{q}) dim {dW} started (available {mem_avail_mb()} MB)")
    try:
        mats = build_lean(p, q)
    except MemoryGuard as e:
        checkpoint(f"doc162 build ({p},{q}) STOPPED by memory guard: {e}"); return
    f = lambda X: sum(c * M for c, M in zip(coeffs(X), mats))
    cas = float(np.real(sum(np.sum(M * M.T) for M in mats)) * -1 / dW)
    V = {"m": mats[:6], "h": mats[6:], "dim": dW, "f": f}
    # closure check: [M_i, M_j] matches the bracket of the generators (spot check on two pairs)
    br = []
    for i, j in ((0, 1), (2, 7)):
        Xi, Xj = G.all[i], G.all[j]; lhs = mats[i] @ mats[j] - mats[j] @ mats[i]; rhs = f(Xi @ Xj - Xj @ Xi)
        br.append(float(np.abs(lhs - rhs).max()))
    Hs = sum(f(X).conj().T @ f(X) for X in R.CS); Hs = (Hs + Hs.conj().T) / 2
    w, U = np.linalg.eigh(Hs); N = U[:, w < 1e-8 * max(1.0, w.max())]
    if N.shape[1]:
        from scipy.sparse.linalg import expm_multiply
        wN = expm_multiply(np.pi / 2 * f(R.OMS), N); ev = np.linalg.eigvals(N.conj().T @ wN)
        swap = (int(N.shape[1]), int(np.sum(np.abs(ev - 1) < 1e-6)))
    else:
        swap = (0, 0)
    rec = dict(pq=(p, q), cas=cas, cas_formula=casimir(p, q), inv=N, swap=swap, dim=dW, bracket_check=br, sv_gap=GAPS.get((p, q)))
    if N.shape[1]:
        guard(f"hom {p},{q}", need=500)
        b, d = C.link_ops_hw(V); rec.update(b=b, d=d)
        rec["dd"] = float(max([np.abs(d[k + 1] @ d[k]).max() if d[k].size and d[k + 1].size else 0.0 for k in range(4)]))
        rec["orth"] = float(max(np.abs(np.array([[np.sum(B1.conj() * B2) for B2 in b[k]] for B1 in b[k]]) - np.eye(len(b[k]))).max() if b[k] else 0.0 for k in b))
        rec["homs"] = [len(b[k]) for k in range(6)]
    pickle.dump(rec, open(fn, "wb"))
    checkpoint(f"doc162 build ({p},{q}) done: dim {dW} cas={cas:.6f} (formula {casimir(p, q)}) bracket={max(br):.1e} u2inv/swap-even={swap} "
               f"homs={rec.get('homs')} dd={rec.get('dd', 0):.1e} orth={rec.get('orth', 0):.1e} ({time.time() - t:.0f}s, available {mem_avail_mb()} MB)")


def load_ops(p, q, work=None):
    work = work or WORK
    fn = os.path.join(work, f"irr_{p}_{q}.pkl")
    if not os.path.exists(fn): return None
    rec = pickle.load(open(fn, "rb"))
    if "b" not in rec: return dict(pq=(p, q), b=None, cas=rec["cas"], dim=rec["dim"], swap=rec["swap"])
    return dict(pq=(p, q), b=rec["b"], d=rec["d"], cas=rec["cas"], dim=rec["dim"], swap=rec["swap"])


# ---------------- way 1 ----------------
def way1(op):
    r = AL.sector_check(op, rates_int=range(1, 17))
    ev = AL.finite_eigs(op)
    cas = casimir(*op["pq"]); pred = sorted([(-7 + math.sqrt(1 + 4 * cas)) / 2, (-7 - math.sqrt(1 + 4 * cas)) / 2])
    r["eigs"] = ev; r["predicted_roots"] = pred
    r["formula_match"] = bool(ev and all(min(abs(complex(x, y) - z) for z in pred) < 1e-6 for x, y in ev))
    r["positive_integer_roots"] = [int(round(x)) for x, y in ev if abs(y) < 1e-8 and abs(x - round(x)) < 1e-6 and round(x) >= 1]
    def excess(lam):
        D3, D4, Tp, M = AL.pencil(op)
        k1 = M(lam).shape[1] - AL.svals_rank(M(lam))[0]; k2 = M(lam + 0.37).shape[1] - AL.svals_rank(M(lam + 0.37))[0]
        g = AL.svals_rank(M(lam))[1] or AL.svals_rank(M(lam + 0.37))[1]
        return k1 - k2, bool(g)
    r["excess"] = {str(l): excess(float(l)) for l in (1, 4, 12, 13)}
    return r


# ---------------- way 2 ----------------
_D1MP = None
def d1_mpmath(dps=50):
    global _D1MP
    if _D1MP is None:
        fn = os.path.join(WORK, "d1_mpmath.pkl")
        if os.path.exists(fn): _D1MP = pickle.load(open(fn, "rb"))
        else:
            import way2137e as W2, mpmath as mp
            W2.STENCIL.setdefault(1, ([-1, 0, 1], [-1, 0, 1], 2))           # central first difference (not in doc 137e)
            cols = []
            for I in range(35):
                e = np.zeros(35); e[I] = 1.0
                cols.append(np.array(W2.coef_fd([C.PHI0, e], 1, h=mp.mpf("1e-20"), dps=dps)).astype(complex))
            _D1MP = np.array(cols).T; pickle.dump(_D1MP, open(fn, "wb"))
    return _D1MP


def mp_kernel_dim(Mx, dps=30):
    import mpmath as mp
    mp.mp.dps = dps
    A_ = mp.matrix([[mp.mpc(complex(z)) for z in row] for row in Mx])
    s = mp.svd_c(A_, compute_uv=False)
    sv = sorted([float(abs(x)) for x in s], reverse=True)
    smax = sv[0] if sv else 1.0
    rk = sum(1 for x in sv if x > 1e-6 * smax); grey = any(1e-9 * smax <= x <= 1e-6 * smax for x in sv)
    return Mx.shape[1] - rk, grey, sv[-3:]


def way2(op, lams=(1.0, 1.37, 4.0, 4.37, 12.0, 12.37, 13.0, 13.37)):
    b, d = op["b"], op["d"]; n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    D1m = d1_mpmath(); Tp = C.theta_prime_hom(b, D1m)
    D3 = lambda lam: S2.d_cone(d, 3, lam, n2, n3); D4 = lambda lam: S2.d_cone(d, 4, lam, n3, n4)
    M = lambda lam: np.vstack([D3(lam), D4(lam) @ Tp])
    ker = {}; grey = False
    for lam in lams:
        kd, g, tail = mp_kernel_dim(M(lam)); ker[str(lam)] = dict(kernel=kd, grey=g, smallest_sv=tail); grey |= g
    exc = {str(l): ker[str(l)]["kernel"] - ker[str(l + 0.37)]["kernel"] for l in (1.0, 4.0, 12.0, 13.0)}
    # gauge test (doc 137b construction) of the excess vectors at integer rates with excess
    gauge = {}
    for l in (1.0, 4.0, 12.0, 13.0):
        if exc[str(l)] <= 0: continue
        Kn = R.null(M(l), tol=1e-9); n0, n1 = len(b[0]), len(b[1])
        Wom = R.coords(b[0], b[2], lambda Am: R.W_OM @ Am) if n0 and n2 else np.zeros((n2, n0))
        Ire = R.coords(b[1], b[2], lambda Am: R.I_RE @ Am) if n1 and n2 else np.zeros((n2, n1))
        Iom = R.coords(b[1], b[1], lambda Am: R.I_OM @ Am) if n1 else np.zeros((n1, n1))
        zeta = np.hstack([-Wom, Ire]); tau = np.hstack([np.zeros((n1, n0)), Iom])
        Lx = np.vstack([(l + 3) * zeta - d[1] @ tau, d[2] @ zeta])
        rkK = R.rank(Kn); rkG = R.rank(Lx) if Lx.size else 0; rkJ = R.rank(np.hstack([Kn, Lx])) if Lx.size else rkK
        gauge[str(l)] = dict(kernel=rkK, gauge_rank=rkG, joint=rkJ, kernel_inside_gauge=int(rkK + rkG - rkJ), genuine=int(rkJ - rkG))
    return dict(kernel=ker, excess=exc, grey=grey, gauge=gauge, D1_mp_vs_exact=float(np.abs(D1m - AL.D1()).max() / np.abs(AL.D1()).max()))


def stage_test(p, q, work=None, tag=""):
    fn = os.path.join(WORK, f"test_{p}_{q}{tag}.json")
    if os.path.exists(fn): return
    op = load_ops(p, q, work)
    if op is None: checkpoint(f"doc162 test ({p},{q}): not built"); return
    if op["b"] is None:
        json.dump(dict(pq=str((p, q)), no_invariants=True, swap=op["swap"]), open(fn, "w")); checkpoint(f"doc162 test ({p},{q}): no U(2)-invariants"); return
    t = time.time(); w1 = way1(op); w2 = way2(op)
    out = dict(pq=str((p, q)), cas=op["cas"], dim=op["dim"], swap=op["swap"], way1=w1, way2=w2)
    json.dump(out, open(fn, "w"), default=str)
    checkpoint(f"doc162 test ({p},{q}){tag}: roots={w1['eigs']} pred={['%.6f' % x for x in w1['predicted_roots']]} match={w1['formula_match']} "
               f"posint={w1['positive_integer_roots']} excess1={w1['excess']} excess2={w2['excess']} gauge={w2['gauge']} H_i={w1['H_i']} H_ii={w1['H_ii']} "
               f"N2={w1['N2_residual']:.1e} grey1={w1['grey']} grey2={w2['grey']} D1mp={w2['D1_mp_vs_exact']:.1e} ({time.time() - t:.0f}s)")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "build": stage_build(int(sys.argv[2]), int(sys.argv[3]))
    elif cmd == "test": stage_test(int(sys.argv[2]), int(sys.argv[3]))
    elif cmd == "control": stage_test(int(sys.argv[2]), int(sys.argv[3]), work="/workspace/sam3-137e-work", tag="_control")
    elif cmd == "d1": d1_mpmath(); checkpoint(f"doc162 way-2 Theta' (mpmath) vs exact: {np.abs(d1_mpmath() - AL.D1()).max() / np.abs(AL.D1()).max():.1e}")
