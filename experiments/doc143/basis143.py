"""Doc 143: U(2)-invariant, swap-even Sp(2)-harmonic basis on CP3 for the Hitchin-flow trial.
Originator: Shawn Dykes. Free, local. Criteria: criteria143.json (commit 85f3bc5)."""
import sys, os, math, itertools, time
import numpy as np
from scipy.linalg import expm, logm
HERE = os.path.dirname(os.path.abspath(__file__))
for p in ("doc137b", "doc137", "doc137c"): sys.path.insert(0, os.path.join(HERE, "..", p))
import nk_cp3 as nk
import rate2_137b as R
G, E = nk.G, nk.E
GENS = G.all                                    # 10 orthonormal sp(2) generators (4x4), first 6 = m, last 4 = h
OMS = R.OMS


def cas_formula(a, b): return 2 * (a * (a + 3) + b * (b + 1))


def labels_upto(C):
    out = []
    for a in range(0, 40):
        for b in range(0, a + 1):
            if cas_formula(a, b) <= C: out.append((a, b))
    return sorted(out, key=lambda ab: cas_formula(*ab))


def null(M, tol=1e-9):
    if M.shape[0] == 0: return np.eye(M.shape[1], dtype=complex)
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * max(1.0, s.max())).sum())
    return vh[r:].conj().T


def build_irrep(a, b):
    """top component of Sym^{2b}(C4) (x) Sym^{a-b}(V5); returns dict with rho on basis gens, dims"""
    p, q = 2 * b, a - b
    if (p, q) == (0, 0):
        z = np.zeros((1, 1), complex)
        return dict(label=(a, b), dim=1, gens=[z] * 10, cas=0.0)
    rho, d = nk.make(p, q)
    mats = [rho(X) for X in GENS]
    Cas = -sum(M @ M for M in mats); Cas = (Cas + Cas.conj().T) / 2
    w, U = np.linalg.eigh(Cas)
    top = w.max(); S = U[:, np.abs(w - top) < 1e-6]
    gens = [S.conj().T @ M @ S for M in mats]
    return dict(label=(a, b), dim=S.shape[1], gens=gens, cas=float(top), S=S, rho=rho)


def rep_matrix(W, X):
    """rho_W(X) for X in sp(2) (4x4) via coefficients in GENS (orthonormal w.r.t. G.g)"""
    c = np.array([G.g(B, X) for B in GENS])
    return sum(ci * M for ci, M in zip(c, W["gens"]))


def invariant_vectors(W):
    """U(2)-invariant, swap-even vectors (orthonormal columns)"""
    if W["dim"] == 1: return np.ones((1, 1), complex)
    Mc = np.vstack([rep_matrix(W, X) for X in R.CS])
    Y = null(Mc)
    if Y.shape[1] == 0: return Y
    wmat = expm(math.pi / 2 * rep_matrix(W, OMS))
    wy = Y.conj().T @ wmat @ Y
    ev, Q = np.linalg.eig(wy)
    keep = np.abs(ev - 1) < 1e-6
    if not keep.any(): return np.zeros((W["dim"], 0), complex)
    Yp = Y @ Q[:, keep]
    q, _ = np.linalg.qr(Yp)
    return q


def _labels(mats_h, zc):
    """joint (h-Casimir, centre charge) labels: returns eigen-basis and label list"""
    Ch = -sum(M @ M for M in mats_h); Ch = (Ch + Ch.conj().T) / 2
    Zm = sum(c * M for c, M in zip(zc, mats_h)); Zh = (-1j * Zm + (-1j * Zm).conj().T) / 2
    # Ch and Zh commute; diagonalise a generic combination
    w, U = np.linalg.eigh(Ch + math.pi * Zh)
    cv = np.real(np.einsum('ij,ik,kj->j', U.conj(), Ch, U)); zv = np.real(np.einsum('ij,ik,kj->j', U.conj(), Zh, U))
    return U, np.round(cv, 6), np.round(zv, 6)


_ZC = None
def centre_coeffs():
    """coefficients (in G.h basis) of the centre of h"""
    global _ZC
    if _ZC is None:
        hs = G.h
        M = np.array([np.concatenate([(sum(np.eye(4)[i, j] * hs[j] for j in range(4)) @ Y - Y @ sum(np.eye(4)[i, j] * hs[j] for j in range(4))).ravel()
                                      for Y in hs]) for i in range(4)]).T
        Mr = np.vstack([M.real, M.imag]); _, s, vt = np.linalg.svd(Mr)
        _ZC = vt[-1].real
    return _ZC


def homH(W, k, tol=1e-9):
    """fast Hom_H(W, Lambda^k m): restrict W to the H-types present in Lambda^k, then solve the intertwining equations"""
    V = {"m": [rep_matrix(W, X) for X in G.m], "h": [rep_matrix(W, X) for X in G.h], "dim": W["dim"]}
    dk = E.dim[k]
    if dk == 0: return V, []
    zc = centre_coeffs()
    Uw, cw, zw = _labels(V["h"], zc)
    Uk, ck, zk = _labels([D.astype(complex) for D in G.Dh[k]], zc)
    present = set(zip(ck.tolist(), zk.tolist()))
    keep = [i for i in range(len(cw)) if (cw[i], zw[i]) in present]
    if not keep: return V, []
    P = Uw[:, keep]
    rh = [P.conj().T @ M @ P for M in V["h"]]; dr = P.shape[1]
    Ts = [np.kron(G.Dh[k][z], np.eye(dr)) - np.kron(np.eye(dk), rh[z].T) for z in range(4)]
    Cs = -sum(T @ T for T in Ts); Cs = (Cs + Cs.conj().T) / 2
    w, U = np.linalg.eigh(Cs)
    Pn = U[:, np.abs(w) < tol * max(1, np.abs(w).max())]
    out = [Pn[:, i].reshape(dk, dr) @ P.conj().T for i in range(Pn.shape[1])]
    # orthonormalise (Frobenius)
    res = []
    for A in out:
        for B_ in res: A = A - np.sum(B_.conj() * A) * B_
        n = math.sqrt(np.sum(np.abs(A) ** 2).real)
        if n > 1e-8: res.append(A / n)
    return V, res


def homH_slow(W, k):
    V = {"m": [rep_matrix(W, X) for X in G.m], "h": [rep_matrix(W, X) for X in G.h], "dim": W["dim"]}
    return V, nk.homH(V, k)


def sample_points(n, seed):
    """Sp(2) elements g with g e0 uniform on S7 (so gH uniform on CP3) and X = log g in sp(2)"""
    rng = np.random.default_rng(seed)
    OM = OMS
    out = []
    while len(out) < n:
        z = rng.normal(size=4) + 1j * rng.normal(size=4); z /= np.linalg.norm(z)
        c2 = -OM @ z.conj()
        v = rng.normal(size=4) + 1j * rng.normal(size=4)
        for u in (z, c2): v = v - np.vdot(u, v) * u
        v /= np.linalg.norm(v); c3 = -OM @ v.conj()
        g = np.column_stack([z, v, c2, c3])
        err = max(np.abs(g.conj().T @ g - np.eye(4)).max(), np.abs(g.T @ OM @ g - OM).max())
        if err > 1e-12: continue
        X = logm(g)
        if np.abs(X + X.conj().T).max() > 1e-10 or np.abs(X.T @ OM + OM @ X).max() > 1e-10: continue
        if np.abs(expm(X) - g).max() > 1e-10: continue
        out.append((g, X))
    return out


def killing_frame(g, Z):
    """frame components (basis G.m) of the Killing field generated by Z in sp(2) at the point gH (left action)"""
    Y = np.linalg.inv(g) @ Z @ g
    return np.array([G.g(Mb, Y) for Mb in G.m]).real


class Basis:
    """Real U(2)-invariant swap-even sections of Lambda^k m (k = 2..5) up to Casimir C, evaluated on samples."""
    def __init__(self, C, nsamp, seed=143, verbose=True, degrees=(2, 3, 4, 5)):
        t0 = time.time()
        self.C = C; self.samples = sample_points(nsamp, seed); self.Ns = nsamp
        self.irreps = []
        for (a, b) in labels_upto(C):
            W = build_irrep(a, b)
            assert abs(W["cas"] - cas_formula(a, b)) < 1e-6, (a, b, W["cas"])
            Y = invariant_vectors(W)
            if Y.shape[1] == 0: continue
            V, b2 = homH(W, 2); _, b3 = homH(W, 3)
            if not b2 and not b3: continue
            hb = {k: homH(W, k)[1] for k in degrees}
            W.update(Y=Y, V=V, hb=hb)
            # rho(g)^{-1} y at samples
            W["vals"] = np.array([expm(-rep_matrix(W, X)) @ Y for (g, X) in self.samples])   # Ns x dim x ny
            self.irreps.append(W)
            if verbose: print(f"  irrep {(a, b)} dim {W['dim']} cas {W['cas']:.0f} ny {Y.shape[1]} homH " +
                              str({k: len(hb[k]) for k in degrees}) + f"  ({time.time() - t0:.0f}s)", flush=True)
        self.deg = {}
        for k in degrees: self._real_basis(k)
        self.D = {}
        for k in degrees:
            if k + 1 in degrees: self.D[k] = self._dmat(k)
        if verbose: print("  basis sizes", {k: self.deg[k]["n"] for k in degrees}, f"({time.time() - t0:.0f}s)", flush=True)

    def _real_basis(self, k):
        dk = E.dim[k]; cols = []; owners = []; coefs = []
        for wi, W in enumerate(self.irreps):
            hb = W["hb"][k]; ny = W["Y"].shape[1]
            if not hb: continue
            m = len(hb) * ny
            F = np.zeros((self.Ns * dk, m), complex)
            for i, Bm in enumerate(hb):
                vals = np.einsum('ad,sdj->saj', Bm, W["vals"])          # Ns x dk x ny
                for j in range(ny): F[:, i * ny + j] = vals[:, :, j].ravel()
            Mreal = np.hstack([F.imag, F.real])
            Nn = null(Mreal, 1e-9).real
            # orthonormalise the real parts of the evaluations
            assert Nn.shape[1] == m, (W["label"], k, Nn.shape, m)
            cvec = Nn[:m] + 1j * Nn[m:]
            Ev = (F @ cvec).real
            q, r = np.linalg.qr(Ev)
            cvec = cvec @ np.linalg.inv(r)
            Ev = (F @ cvec).real
            for c in range(m):
                cols.append(Ev[:, c]); owners.append(wi); coefs.append(cvec[:, c].reshape(len(hb), ny))
        Psi = np.array(cols).T if cols else np.zeros((self.Ns * dk, 0))
        self.deg[k] = dict(n=len(cols), Psi=Psi, owner=np.array(owners), coef=coefs, pinv=np.linalg.pinv(Psi) if cols else None)

    def _dmat(self, k):
        d0, d1 = self.deg[k], self.deg[k + 1]
        D = np.zeros((d1["n"], d0["n"]))
        for wi, W in enumerate(self.irreps):
            src = np.where(d0["owner"] == wi)[0]; dst = np.where(d1["owner"] == wi)[0]
            if len(src) == 0 or len(dst) == 0: continue
            hk, hk1 = W["hb"][k], W["hb"][k + 1]
            Dw = nk.dmat(W["V"], k, hk, hk1)                               # complex, on hom index
            Cdst = np.array([d1["coef"][j].ravel() for j in dst]).T          # (nh1*ny) x ndst
            A = np.vstack([Cdst.real, Cdst.imag])
            for jj, j in enumerate(src):
                out = (Dw @ d0["coef"][j]).ravel()
                x, *_ = np.linalg.lstsq(A, np.concatenate([out.real, out.imag]), rcond=None)
                D[dst, j] = x
        return D

    # pointwise evaluation / projection
    def eval(self, k, c): return (self.deg[k]["Psi"] @ c).reshape(self.Ns, E.dim[k])
    def proj(self, k, vals): return self.deg[k]["pinv"] @ vals.reshape(-1)
    def proj_res(self, k, vals):
        c = self.proj(k, vals); r = self.deg[k]["Psi"] @ c - vals.reshape(-1)
        return c, float(np.linalg.norm(r) / max(np.linalg.norm(vals), 1e-300))
