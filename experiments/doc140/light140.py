"""Doc 140 (door four), part A and B2: the light-first (twistor) structure of the Atiyah-Witten cone C(CP3) and the
rate-1 squashing mode. Originator: Shawn Dykes. Criteria: criteria140.json (pushed before any code). Free, local."""
import sys, os, json, math, time
import numpy as np
from scipy.linalg import expm, logm
HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("doc137b", "doc137c", "doc137", "doc136"):
    sys.path.insert(0, os.path.join(HERE, "..", sub))
import nk_cp3 as nk
import rate2_137b as R
import g2alg as A
import second137c as S2
G, E6 = nk.G, nk.E
GEN = R.GEN
OM = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]]).astype(complex)
K = (-1j * GEN).real                      # diag(1,1,-1,-1): the (2,2) Hermitian form = twistor norm [A-Sigma]
E1 = np.array([1, 0, 0, 0], complex)
PHI0 = S2.PHI0
PROG = "/workspace/sam3-light-progress.txt"


def checkpoint(msg):
    open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " doc140 " + msg + "\n"); print(msg, flush=True)


# ---------------- twistor structures ----------------
def jmap(Z): return OM @ Z.conj()
def sigma(Z): return float(np.real(np.vdot(Z, K @ Z)) / np.vdot(Z, Z).real)


def fiber_basis(Z):
    Z = Z / np.linalg.norm(Z); W = jmap(Z); return np.stack([Z, W / np.linalg.norm(W)], 1)


def gammas():
    """orthonormal basis (tr(AB) = 4 delta) of traceless Hermitian 4x4 matrices commuting with j (the 5 of Sp(2))"""
    basis = []
    for a in range(4):
        for b in range(a, 4):
            for ph in ([1] if a == b else [1, 1j]):
                M = np.zeros((4, 4), complex); M[a, b] = ph; M[b, a] = np.conj(ph); basis.append(M)
    def cons(M):   # j M = M j  <=>  OM conj(M) = M OM ; traceless
        c = OM @ M.conj() - M @ OM
        return np.concatenate([c.real.ravel(), c.imag.ravel(), [np.trace(M).real]])
    Mx = np.array([cons(M) for M in basis]).T
    _, s, Vt = np.linalg.svd(Mx); null = Vt[(s > 1e-10).sum():]
    Gs = [sum(c * M for c, M in zip(v, basis)) for v in null]
    out = []
    for M in Gs:
        for U in out: M = M - np.trace(U @ M).real / 4 * U
        n = math.sqrt(np.trace(M @ M).real / 4)
        if n > 1e-10: out.append(M / n)
    # split: commuting with K (U(2)-fixed directions) first
    com = [M for M in out if np.abs(M @ K - K @ M).max() < 1e-12]
    if len(com) != 3:   # rotate basis to diagonalise ad_K
        P = np.array([[np.trace(a @ (K @ b @ K)).real / 4 for b in out] for a in out]); w, U = np.linalg.eigh(P)
        out = [sum(U[i, k] * out[i] for i in range(5)) for k in range(5)]
        com = [out[k] for k in range(5) if w[k] > 0]; anti = [out[k] for k in range(5) if w[k] < 0]
    else:
        anti = [M for M in out if np.abs(M @ K + K @ M).max() < 1e-12]
    return com, anti


GC, GA = gammas()


def s4_point(Z):
    """x in R5 = R3 (U(2)-fixed) + R2: P = (ZZ^+ + jZ jZ^+)/|Z|^2 = (1 + x.Gamma)/2"""
    F = fiber_basis(Z); P = F @ F.conj().T
    xc = np.array([np.trace(P @ M).real / 2 for M in GC]); xa = np.array([np.trace(P @ M).real / 2 for M in GA])
    return xc, xa


def F14(Z):
    """U(2)-invariant degree-2 harmonic on S4 pulled back: F = 5|x_par|^2 - 3 (|x| = 1)"""
    xc, xa = s4_point(Z); return 5 * xc @ xc - 3 * (xc @ xc + xa @ xa)


# ---------------- group elements for points ----------------
def g_for(Z, rng=None):
    """an element of Sp(2) with g e1 = Z/|Z| (columns Z, W, -jZ, -jW)"""
    Z = Z / np.linalg.norm(Z); jZ = jmap(Z)
    rng = rng or np.random.default_rng(0)
    while True:
        W = rng.normal(size=4) + 1j * rng.normal(size=4)
        W = W - np.vdot(Z, W) * Z - np.vdot(jZ, W) * jZ
        if np.linalg.norm(W) > 1e-3: break
    W = W / np.linalg.norm(W)
    g = np.stack([Z, W, -jZ, -jmap(W)], 1)
    return g


def in_sp2(g): return max(np.abs(g.conj().T @ g - np.eye(4)).max(), np.abs(g.T @ OM @ g - OM).max())


def alg_of(g):
    X = logm(g); X = (X - X.conj().T) / 2
    # project onto sp(2) (it is in sp(2) for generic g; residual reported)
    coeffs = [nk.herm_ip(b, X) for b in nk.B]; Xp = sum(c * b for c, b in zip(coeffs, nk.B))
    return Xp, float(np.abs(expm(Xp) - g).max())


# ---------------- vertical / horizontal split at the base point ----------------
def vh_split():
    """vertical = X in m with X e1 in span(e1, j e1); returns orthonormal R^6 coordinate projectors (G.m frame)"""
    jE = jmap(E1); Pfib = np.outer(E1, E1.conj()) + np.outer(jE, jE.conj())
    M = np.array([np.concatenate([((np.eye(4) - Pfib) @ X @ E1).real, ((np.eye(4) - Pfib) @ X @ E1).imag]) for X in G.m]).T
    _, s, Vt = np.linalg.svd(M); r = int((s > 1e-10).sum()); Vv = Vt[r:].T      # 6 x 2
    PV = Vv @ Vv.T; PH = np.eye(6) - PV
    return PV, PH, int(Vv.shape[1])


PV6, PH6, DIMV = vh_split()
P7 = {"r": np.zeros((7, 7)), "V": np.zeros((7, 7)), "H": np.zeros((7, 7))}
P7["r"][0, 0] = 1; P7["V"][1:, 1:] = PV6; P7["H"][1:, 1:] = PH6


# ---------------- h from eta: eta = i_phi(h) + X _| psi ----------------
PHIT = A.full(PHI0, 3)
GMET, _ = A.metric(PHI0)
if GMET is None: GMET, _ = A.metric(PHI0, -1); ORIENT = -1
else: ORIENT = 1
PSI0 = A.hodge(PHI0, 3, GMET)
PSIT = A.full(PSI0, 4)
SYM_BASIS = []
for a in range(7):
    for b in range(a, 7):
        S = np.zeros((7, 7)); S[a, b] = S[b, a] = (1.0 if a == b else 1 / math.sqrt(2)); SYM_BASIS.append(S)


def i_phi(h):
    T = np.einsum('ad,dbc->abc', h, PHIT) + np.einsum('bd,adc->abc', h, PHIT) + np.einsum('cd,abd->abc', h, PHIT)
    return A.compress(T, 3)


def i_psi(v): return A.compress(np.tensordot(v, PSIT, axes=([0], [0])), 3)


LMAP = np.array([i_phi(S) for S in SYM_BASIS] + [i_psi(np.eye(7)[i]) for i in range(7)]).T    # 35 x 35
LINV = np.linalg.inv(LMAP)


def h_of(eta):
    c = LINV @ eta; h = sum(ci * S for ci, S in zip(c[:28], SYM_BASIS)); return h, c[28:]


def h_way2(eta, step=1e-4):
    """way 2: metric derivative from Bryant's formula, Richardson-combined central differences (real eta only)"""
    def dg(hh):
        gp, _ = A.metric(PHI0 + hh * eta, ORIENT); gm, _ = A.metric(PHI0 - hh * eta, ORIENT); return (gp - gm) / (2 * hh)
    return (4 * dg(step / 2) - dg(step)) / 3


BLOCKS = ["rr", "rV", "rH", "VV_tr", "VV_0", "VH", "HH_tr", "HH_0"]


def blocks(h):
    """split a complex symmetric 7x7 h into the 8 blocks; returns dict of squared norms and trace amplitudes"""
    Pr, Pv, Ph = P7["r"], P7["V"], P7["H"]
    out = {}
    hrr = Pr @ h @ Pr; out["rr"] = np.sum(np.abs(hrr) ** 2)
    out["rV"] = 2 * np.sum(np.abs(Pr @ h @ Pv) ** 2); out["rH"] = 2 * np.sum(np.abs(Pr @ h @ Ph) ** 2)
    hvv = Pv @ h @ Pv; tv = np.trace(hvv); hvv0 = hvv - tv / DIMV * Pv
    out["VV_tr"] = abs(tv) ** 2 / DIMV; out["VV_0"] = np.sum(np.abs(hvv0) ** 2)
    out["VH"] = 2 * np.sum(np.abs(Pv @ h @ Ph) ** 2)
    hhh = Ph @ h @ Ph; th = np.trace(hhh); hhh0 = hhh - th / (6 - DIMV) * Ph
    out["HH_tr"] = abs(th) ** 2 / (6 - DIMV); out["HH_0"] = np.sum(np.abs(hhh0) ** 2)
    amps = dict(r=hrr[0, 0], V=tv / DIMV, H=th / (6 - DIMV))
    return {k: float(v) for k, v in out.items()}, amps


def fractions(bl):
    tot = sum(bl.values()); fr = {k: v / tot for k, v in bl.items()}; fr["Q"] = fr["rr"] + fr["VV_tr"] + fr["HH_tr"]; return fr


# ---------------- way 1: Schur (Hilbert-Schmidt) averages ----------------
def schur_fractions(Ahat):
    """Ahat: 35 x dV H-equivariant. L2(CP3)-average block fractions = HS norms (Schur orthogonality)."""
    dV = Ahat.shape[1]; tot = {k: 0.0 for k in BLOCKS}; pi7 = 0.0; pi1 = 0.0
    U, s, Vh = np.linalg.svd(Ahat, full_matrices=False)
    for k in range(len(s)):          # HS norm via an orthonormal set of columns: sum over basis vectors of V
        pass
    for col in range(dV):
        eta = Ahat[:, col]
        h, v = h_of(eta); bl, _ = blocks(h - np.trace(h) / 7 * np.eye(7))
        for kk in BLOCKS: tot[kk] += bl[kk]
        pi1 += abs(np.trace(h)) ** 2 / 7; pi7 += float(np.sum(np.abs(v) ** 2))
    fr = fractions(tot)
    return fr, dict(pi1_sq=pi1, pi7_sq=pi7, h0_sq=sum(tot.values()))


# ---------------- modes ----------------
def mode_hom(pq, lam):
    V, lab, cas = R.irrep(*pq)
    b, d = S2.link_ops(V)
    n1, n2, n3, n4 = len(b[1]), len(b[2]), len(b[3]), len(b[4])
    Z = lambda r, c: np.zeros((r, c))
    sysm = np.vstack([np.hstack([d[2], -(lam + 3) * np.eye(n3)]), np.hstack([Z(n4, n2), d[3]]),
                      np.hstack([d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])
    Sx = R.null(sysm)
    # gauge part at this rate (doc 137b Lx), to pick the genuine direction orthogonal to gauge
    n0 = len(b[0])
    Wom = R.coords(b[0], b[2], lambda Am: R.W_OM @ Am) if n0 and n2 else np.zeros((n2, n0))
    Ire = R.coords(b[1], b[2], lambda Am: R.I_RE @ Am) if n1 and n2 else np.zeros((n2, n1))
    Iom = R.coords(b[1], b[1], lambda Am: R.I_OM @ Am) if n1 else np.zeros((n1, n1))
    zeta = np.hstack([-Wom, Ire]); tau = np.hstack([Z(n1, n0), Iom])
    Lx = np.vstack([(lam + 3) * zeta - d[1] @ tau, d[2] @ zeta])
    Gs = Lx[:, np.linalg.svd(Lx, compute_uv=False) > -1] if Lx.size else Lx
    Qg, _ = np.linalg.qr(Lx) if Lx.size else (np.zeros((n2 + n3, 0)), None)
    rg = np.linalg.matrix_rank(Lx, tol=1e-8) if Lx.size else 0
    Qg = Qg[:, :rg]
    # genuine = component of the solution space orthogonal to the gauge directions
    Pn = Sx - Qg @ (Qg.conj().T @ Sx)
    u, s, vh = np.linalg.svd(Pn, full_matrices=False); keep = u[:, s > 1e-8]
    c = keep[:, 0] if keep.shape[1] else Sx[:, 0]          # pure-gauge control modes: take the solution itself
    v0 = R.null(np.vstack([V["f"](X) for X in R.CS]))[:, 0]
    to_hom = lambda cc: A.emb(2, True) @ S2.to_hom(b[2], cc[:n2]) + A.emb(3, False) @ S2.to_hom(b[3], cc[n2:])
    Ahat = to_hom(c)
    gauge_homs = [to_hom(Lx[:, i]) for i in range(Lx.shape[1])]
    return dict(V=V, b=b, d=d, Ahat=Ahat, v0=v0, n_sol=int(Sx.shape[1]), n_genuine=int(keep.shape[1]), gauge_rank=int(rg), gauge_homs=gauge_homs, lab=lab)


def section_value(md, X):
    """value of the U(2)-invariant section at g = expm(X): Ahat rho(g)^{-1} v0"""
    return md["Ahat"] @ (expm(-md["V"]["f"](X)) @ md["v0"])
