"""Doc 115 helper: harmonic analysis on SU(3)/T^2 by Frobenius reciprocity. An equivariant k-form in the V-isotypic
component is A in Hom_T(V, Lambda^k m*), f_I(g) = A_I rho(g)^{-1} v; left-invariant derivative X.A = -A rho(X).
Coframe e^1..e^6 dual to X12,Y12,X23,Y23,X31,Y31, orthonormal for <A,B> = -1/2 tr AB (= -B/12, Ric = 5g)."""
import itertools, math
import numpy as np
def E(i, j): M = np.zeros((3, 3), complex); M[i, j] = 1; return M
PAIRS = [(0, 1), (1, 2), (2, 0)]
BASIS = []
for (i, j) in PAIRS: BASIS += [E(i, j) - E(j, i), 1j * (E(i, j) + E(j, i))]
TB = [1j * np.diag([1, -1, 0]), 1j * np.diag([0, 1, -1])]
FULL = BASIS + [1j * np.diag([1, -1, 0]) / 1.0, 1j * np.diag([1, 1, -2]) / math.sqrt(3)]   # orthonormal basis of su(3)
ip = lambda A, B: float(np.real(-0.5 * np.trace(A @ B)))
C = np.zeros((6, 6, 6))
for a in range(6):
    for b in range(6):
        Br = BASIS[a] @ BASIS[b] - BASIS[b] @ BASIS[a]
        for c in range(6): C[a, b, c] = ip(Br, BASIS[c])
CT = np.zeros((2, 6, 6))
for h in range(2):
    for a in range(6):
        Br = TB[h] @ BASIS[a] - BASIS[a] @ TB[h]
        for c in range(6): CT[h, a, c] = ip(Br, BASIS[c])
IDX = {k: list(itertools.combinations(range(6), k)) for k in range(7)}
POS = {k: {I: n for n, I in enumerate(IDX[k])} for k in range(7)}
def psign(seq):
    s = 1; a = list(seq)
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] == a[j]: return 0, None
            if a[i] > a[j]: s = -s
    return s, tuple(sorted(a))
# ---------------- representations ----------------
def sym_rep(p, conj=False):
    """Sym^p(C^3) (or its conjugate): returns function X -> matrix (Lie algebra action) on monomial basis."""
    mons = [m for m in itertools.product(range(p + 1), repeat=3) if sum(m) == p]
    idx = {m: n for n, m in enumerate(mons)}
    def act(X):
        Xc = np.conj(X) if conj else X; M = np.zeros((len(mons), len(mons)), complex)
        for m in mons:  # X acts as derivation: x_j -> sum_i X_ij x_i
            for j in range(3):
                if m[j] == 0: continue
                for i in range(3):
                    if Xc[i, j] == 0: continue
                    mm = list(m); mm[j] -= 1; mm[i] += 1
                    M[idx[tuple(mm)], idx[m]] += m[j] * Xc[i, j]
        return M
    def grp(g):
        gc = np.conj(g) if conj else g; M = np.zeros((len(mons), len(mons)), complex)
        # monomial x^m -> prod (g x)_j^{m_j}; compute by polynomial expansion
        for m in mons:
            poly = {(0, 0, 0): 1.0 + 0j}
            for j in range(3):
                for _ in range(m[j]):
                    new = {}
                    for mon, c in poly.items():
                        for i in range(3):
                            if gc[i, j] == 0: continue
                            mm = list(mon); mm[i] += 1; new[tuple(mm)] = new.get(tuple(mm), 0) + c * gc[i, j]
                    poly = new
            for mon, c in poly.items(): M[idx[mon], idx[m]] += c
        return M
    return act, grp, len(mons)
def irrep(p, q):
    """V_{p,q} as the top Casimir eigenspace of Sym^p C^3 (x) Sym^q conj(C^3); returns (act, grp, dim, -Casimir).
    Monomials are rescaled by sqrt(m!) (Fischer inner product) so the U(3) action is unitary; the Casimir is then
    Hermitian and its top eigenspace is taken with an orthonormal basis (eigh)."""
    a1, g1, n1 = sym_rep(p); a2, g2, n2 = sym_rep(q, conj=True)
    def scal(r):
        mons = [m for m in itertools.product(range(r + 1), repeat=3) if sum(m) == r]
        return np.array([math.sqrt(math.prod(math.factorial(x) for x in m)) for m in mons])
    S = np.kron(scal(p), scal(q))
    def act0(X): return (S[:, None] * (np.kron(a1(X), np.eye(n2)) + np.kron(np.eye(n1), a2(X)))) / S[None, :]
    def grp0(g): return (S[:, None] * np.kron(g1(g), g2(g))) / S[None, :]
    Cas = sum(act0(X) @ act0(X) for X in FULL)
    w, v = np.linalg.eigh(-(Cas + Cas.conj().T) / 2)
    lam = w.max(); P = v[:, np.isclose(w, lam, atol=1e-6)]
    def act(X): return P.conj().T @ act0(X) @ P
    def grp(g): return P.conj().T @ grp0(g) @ P
    return act, grp, P.shape[1], float(lam)
def adjoint_real():
    """su(3) as a real 8-dim rep in the orthonormal basis FULL (first six = m, last two = t)."""
    def act(X): return np.array([[ip(X @ b - b @ X, a) for b in FULL] for a in FULL])
    def grp(g): return np.array([[ip(g @ b @ np.linalg.inv(g), a) for b in FULL] for a in FULL])
    return act, grp, 8
# ---------------- equivariant forms ----------------
def tact(A, k, h):
    """infinitesimal T-action on form indices of A (shape (nI, dimV))."""
    out = np.zeros_like(A)
    for n, I in enumerate(IDX[k]):
        for j in range(k):
            for c in range(6):
                cc = CT[h, I[j], c]
                if cc == 0: continue
                J = list(I); J[j] = c; s, Js = psign(J)
                if s: out[n] -= cc * s * A[POS[k][Js]]
    return out
def hom_basis(act, dim, k, sgn=+1, real=False):
    """orthonormal basis of Hom_T(V, Lambda^k m*): -A rho(H) + sgn * tact(A) = 0 for H in t."""
    nI = len(IDX[k]); N = nI * dim
    rows = []
    for h in range(2):
        R = act(TB[h]); M = np.zeros((N, N), complex)
        for col in range(N):
            A = np.zeros(N, complex); A[col] = 1; A = A.reshape(nI, dim)
            M[:, col] = (-A @ R + sgn * tact(A, k, h)).reshape(-1)
        rows.append(M)
    Mx = np.vstack(rows)
    if real: Mx = np.vstack([Mx.real, Mx.imag])
    u, s, vh = np.linalg.svd(Mx)
    null = vh[np.sum(s > 1e-9):].conj().T
    if real: null = np.linalg.qr(null.real)[0] if null.size else null.real
    return null            # columns: vec(A) orthonormal
def dmat(act, dim, k):
    """matrix of d: Lambda^k-valued -> Lambda^{k+1}-valued (full ambient coordinates)."""
    nI, nJ = len(IDX[k]), len(IDX[k + 1]); Rs = [act(b) for b in BASIS]
    M = np.zeros((nJ * dim, nI * dim), complex)
    for col in range(nI * dim):
        A = np.zeros(nI * dim, complex); A[col] = 1; A = A.reshape(nI, dim); out = np.zeros((nJ, dim), complex)
        for nj, J in enumerate(IDX[k + 1]):
            for i in range(k + 1):
                rest = J[:i] + J[i + 1:]
                if k == 0: out[nj] += (-1) ** i * (-A[0] @ Rs[J[i]])
                else: out[nj] += (-1) ** i * (-A[POS[k][rest]] @ Rs[J[i]])
            for i in range(k + 1):
                for l in range(i + 1, k + 1):
                    rest = [J[x] for x in range(k + 1) if x not in (i, l)]
                    for c in range(6):
                        cc = C[J[i], J[l], c]
                        if cc == 0: continue
                        s, Js = psign([c] + rest)
                        if s: out[nj] += (-1) ** (i + l) * cc * s * A[POS[k][Js]]
        M[:, col] = out.reshape(-1)
    return M
def hodge6(k):
    """Hodge star on Lambda^k m* (orthonormal), orientation e^123456."""
    M = np.zeros((len(IDX[6 - k]), len(IDX[k])))
    for n, I in enumerate(IDX[k]):
        comp = tuple(i for i in range(6) if i not in I); s, _ = psign(I + comp); M[POS[6 - k][comp], n] = s
    return M
def pullback(N, k):
    """(N^* alpha)(e_I) = alpha(N e_i1, ..., N e_ik) with N e_i = sum_j N[j, i] e_j."""
    M = np.zeros((len(IDX[k]), len(IDX[k])))
    for a, I in enumerate(IDX[k]):
        for b, J in enumerate(IDX[k]): M[a, b] = np.linalg.det(N[np.ix_(J, I)]) if k else 1.0
    return M
def admat(g):
    return np.array([[ip(g @ BASIS[b] @ np.linalg.inv(g), BASIS[a]) for b in range(6)] for a in range(6)])
