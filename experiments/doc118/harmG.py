"""Doc 118 helper: harmonic analysis on a 6-dimensional homogeneous nearly-Kahler space G/K (K connected) by Frobenius
reciprocity, generalising doc 115's harm115 (which is hard-wired to SU(3)/T^2).  The NK structure is the canonical one of
the 3-symmetric space: J = (2 theta + 1)/sqrt(3) on m for the order-3 automorphism theta, with the metric scaled so that
d omega = 3 Re Omega and d Im Omega = -2 omega^2 (Ric = 5 g)."""
import itertools, math
import numpy as np
from scipy.linalg import null_space, expm
IDX = {k: list(itertools.combinations(range(6), k)) for k in range(7)}
POS = {k: {I: n for n, I in enumerate(IDX[k])} for k in range(7)}
def psign(seq):
    s = 1; a = list(seq)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] == a[j]: return 0, None
            if a[i] > a[j]: s = -s
    return s, tuple(sorted(a))
def wedge(a, k, b, l):
    out = np.zeros(len(IDX[k + l]), complex if (np.iscomplexobj(a) or np.iscomplexobj(b)) else float)
    for i, I in enumerate(IDX[k]):
        if a[i] == 0: continue
        for j, J in enumerate(IDX[l]):
            if b[j] == 0: continue
            s, K_ = psign(I + J)
            if s: out[POS[k + l][K_]] += s * a[i] * b[j]
    return out
def pullback(N, k):
    M = np.zeros((len(IDX[k]), len(IDX[k])))
    for a, I in enumerate(IDX[k]):
        for b, J in enumerate(IDX[k]): M[a, b] = np.linalg.det(N[np.ix_(J, I)]) if k else 1.0
    return M
def orthobasis(mats, ip):
    """Gram-Schmidt a list of real-linearly independent matrices w.r.t. ip."""
    out = []
    for X in mats:
        Y = X - sum(ip(X, B) * B for B in out)
        n = math.sqrt(max(ip(Y, Y), 0))
        if n > 1e-10: out.append(Y / n)
    return out
class HSpace:
    def __init__(self, gB, kB, theta, name, c=0.5):
        """gB: spanning set of g (matrices), kB: spanning set of k, theta: linear map on matrices (automorphism of order 3)."""
        self.name = name; self.c = c
        ip0 = lambda A, B: float(np.real(-c * np.trace(A @ B)))
        K0 = orthobasis(kB, ip0)
        proj = lambda X: X - sum(ip0(X, B) * B for B in K0)
        M0 = orthobasis([proj(X) for X in gB], ip0)
        assert len(M0) == 6, len(M0)
        self.theta = theta
        self._setup(M0, K0, ip0, 1.0)
        # NK normalisation: scale s so that |d omega| = 6 (= 3 |Re Omega|, |Re Omega|^2 = 4)
        om = self.omega(); D = np.linalg.norm(self.dtriv(2) @ om); s = D / 6.0
        self._setup([X / s for X in M0], [X / s for X in K0], ip0, s)
    def _setup(self, M, K, ip0, s):
        self.s = s; self.M = M; self.K = K
        self.ip = lambda A, B: s * s * ip0(A, B)          # metric in which M, K are orthonormal
        ip = self.ip
        self.C = np.array([[[ip(M[a] @ M[b] - M[b] @ M[a], M[c]) for c in range(6)] for b in range(6)] for a in range(6)])
        self.CT = np.array([[[ip(H @ M[a] - M[a] @ H, M[c]) for c in range(6)] for a in range(6)] for H in K])
        th = np.array([[ip(self.theta(M[b]), M[a]) for b in range(6)] for a in range(6)])
        self.J = (2 * th + np.eye(6)) / math.sqrt(3)
    def full(self): return self.M + self.K
    def omega(self, sign=1):
        J = sign * self.J; om = np.zeros(15)
        for n, (a, b) in enumerate(IDX[2]): om[n] = self.ip_vec(J, a, b)
        return om
    def ip_vec(self, J, a, b): return J[b, a]            # omega(e_a, e_b) = g(J e_a, e_b)
    def tact(self, A, k, h):
        out = np.zeros_like(A)
        for n, I in enumerate(IDX[k]):
            for j in range(k):
                for c in range(6):
                    cc = self.CT[h, I[j], c]
                    if abs(cc) < 1e-14: continue
                    J = list(I); J[j] = c; s, Js = psign(J)
                    if s: out[n] -= cc * s * A[POS[k][Js]]
        return out
    def hom_basis(self, act, dim, k, real=False):
        nI = len(IDX[k]); N = nI * dim; rows = []
        for h in range(len(self.K)):
            R = act(self.K[h]); Mx = np.zeros((N, N), complex)
            for col in range(N):
                A = np.zeros(N, complex); A[col] = 1; A = A.reshape(nI, dim)
                Mx[:, col] = (-A @ R + self.tact(A, k, h)).reshape(-1)
            rows.append(Mx)
        Mx = np.vstack(rows)
        if real: Mx = np.vstack([Mx.real, Mx.imag])
        _, sv, vh = np.linalg.svd(Mx); null = vh[np.sum(sv > 1e-9):].conj().T
        if real: null = np.linalg.qr(null.real)[0] if null.size else null.real
        return null
    def dmat(self, act, dim, k):
        nI, nJ = len(IDX[k]), len(IDX[k + 1]); Rs = [act(b) for b in self.M]
        Mx = np.zeros((nJ * dim, nI * dim), complex)
        for col in range(nI * dim):
            A = np.zeros(nI * dim, complex); A[col] = 1; A = A.reshape(nI, dim); out = np.zeros((nJ, dim), complex)
            for nj, J in enumerate(IDX[k + 1]):
                for i in range(k + 1):
                    rest = J[:i] + J[i + 1:]
                    out[nj] += (-1) ** i * (-A[POS[k][rest] if k else 0] @ Rs[J[i]])
                for i in range(k + 1):
                    for l in range(i + 1, k + 1):
                        rest = [J[x] for x in range(k + 1) if x not in (i, l)]
                        for c in range(6):
                            cc = self.C[J[i], J[l], c]
                            if abs(cc) < 1e-14: continue
                            s, Js = psign([c] + rest)
                            if s: out[nj] += (-1) ** (i + l) * cc * s * A[POS[k][Js]]
            Mx[:, col] = out.reshape(-1)
        return Mx
    def dtriv(self, k): return self.dmat(lambda X: np.zeros((1, 1)), 1, k).real
    def casimir(self, act): return -sum(act(X) @ act(X) for X in self.full())
# ---------------- representations ----------------
def sym_power(base, p):
    """Sym^p of a rep given by base(X) (n x n matrices, unitary for anti-Hermitian X); Fischer-unitary monomial basis."""
    def act(X):
        B = base(X); n = B.shape[0]
        mons = [m for m in itertools.product(range(p + 1), repeat=n) if sum(m) == p]
        idx = {m: i for i, m in enumerate(mons)}
        S = np.array([math.sqrt(math.prod(math.factorial(x) for x in m)) for m in mons])
        Mx = np.zeros((len(mons), len(mons)), complex)
        for m in mons:
            for j in range(n):
                if m[j] == 0: continue
                for i in range(n):
                    if B[i, j] == 0: continue
                    mm = list(m); mm[j] -= 1; mm[i] += 1
                    Mx[idx[tuple(mm)], idx[m]] += m[j] * B[i, j]
        return (S[:, None] * Mx) / S[None, :]
    return act
def tensor(a1, a2):
    def act(X):
        A, B = a1(X), a2(X); return np.kron(A, np.eye(B.shape[0])) + np.kron(np.eye(A.shape[0]), B)
    return act
def top_component(space, act0):
    """top Casimir eigenspace of a unitary rep (an irreducible summand); returns (act, dim, casimir)."""
    Cas = space.casimir(act0); Cas = (Cas + Cas.conj().T) / 2
    w, v = np.linalg.eigh(Cas); lam = w.max(); P = v[:, np.isclose(w, lam, atol=1e-6)]
    return (lambda X: P.conj().T @ act0(X) @ P), P.shape[1], float(lam)
def trivial(X): return np.zeros((1, 1), complex)
