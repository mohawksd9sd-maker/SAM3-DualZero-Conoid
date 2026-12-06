"""Doc 145 addendum (level 5): memory-lean construction of the SU(3) irreps (j,j) as the kernel of the invariant contraction
sum_i a_i (x) b_i on Sym^j C^3 (x) Sym^j conj(C^3), weight block by weight block, with sparse generators.
Criteria: criteria145_level5_addendum.json (commit 86b071b). Originator: Shawn Dykes."""
import itertools, math, os, sys, pickle
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import flag145 as F, stageA145 as SA
G, E = F.G, F.E


def fock_basis(p):
    b = [a for a in itertools.product(range(p + 1), repeat=3) if sum(a) == p]
    return b, {a: i for i, a in enumerate(b)}


def fock_sparse(p, M):
    """same convention as nk_cp3.fock: sum_ij M_ij a_i^dag a_j on the orthonormal Fock basis"""
    b, idx = fock_basis(p); rows, cols, vals = [], [], []
    for j, a in enumerate(b):
        for i1 in range(3):
            for j1 in range(3):
                if M[i1, j1] == 0 or a[j1] == 0: continue
                c = list(a); c[j1] -= 1; c[i1] += 1
                rows.append(idx[tuple(c)]); cols.append(j)
                vals.append(M[i1, j1] * math.sqrt(a[j1] * (a[i1] + 1 if i1 != j1 else a[i1])))
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(b), len(b)), dtype=complex)


def annihilator(p, i):
    """a_i: Sym^p -> Sym^{p-1} (orthonormal Fock bases)"""
    b, idx = fock_basis(p); b1, idx1 = fock_basis(p - 1); rows, cols, vals = [], [], []
    for j, a in enumerate(b):
        if a[i] == 0: continue
        c = list(a); c[i] -= 1; rows.append(idx1[tuple(c)]); cols.append(j); vals.append(math.sqrt(a[i]))
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(b1), len(b)))


def irrep_jj(j):
    bA, _ = fock_basis(j); n = len(bA)
    gen = lambda X: sp.kron(fock_sparse(j, X), sp.identity(n), format="csr") + sp.kron(sp.identity(n), fock_sparse(j, X.conj()), format="csr")
    Cn = sum(sp.kron(annihilator(j, i), annihilator(j, i), format="csr") for i in range(3))
    # weights of product basis vectors: occupation(a) - occupation(b)
    wts = [tuple(np.array(a) - np.array(c)) for a in bA for c in bA]
    groups = {}
    for k, w in enumerate(wts): groups.setdefault(w, []).append(k)
    cols = []
    Cd = Cn.tocsc()
    for w, ks in groups.items():
        sub = Cd[:, ks].toarray()
        rows = np.nonzero(np.abs(sub).sum(axis=1))[0]
        sub = sub[rows] if rows.size else np.zeros((0, len(ks)))
        N = SA.null(sub) if sub.shape[0] else np.eye(len(ks))
        for c in range(N.shape[1]):
            v = np.zeros(n * n, complex); v[ks] = N[:, c]; cols.append(v)
    S = np.array(cols).T
    assert S.shape[1] == F.dim_formula(j, j), (j, S.shape)
    mats = {}
    f = lambda X: S.conj().T @ (gen(X) @ S)
    V = {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": S.shape[1]}
    Cas = -sum(M @ M for M in V["m"] + V["h"]); cas = float(np.real(np.trace(Cas)) / S.shape[1])
    return V, cas, float(np.abs(Cas - cas * np.eye(S.shape[1])).max())


def dmat_lean(V, k, bk, bk1):
    if not bk or not bk1: return np.zeros((len(bk1), len(bk)), complex)
    B1 = np.array(bk1).reshape(len(bk1), -1).conj()
    cols = []
    for A in bk:
        dA = G.d0[k] @ A
        for i in range(6): dA = dA - E.eps[k][i] @ (A @ V["m"][i])
        cols.append(B1 @ dA.reshape(-1))
    return np.array(cols).T


def build(j, path):
    V, cas, cerr = irrep_jj(j)
    b = {k: F.homH(V, k) for k in range(6)}
    d = {k: dmat_lean(V, k, b[k], b[k + 1]) for k in range(5)}
    N = SA.null(np.vstack([sum(G.g(e, X) * M for e, M in zip(G.all, V["m"] + V["h"])) for X in SA.U2]))
    Vs = {kk: V[kk] for kk in ("m", "h", "dim")}
    pickle.dump((Vs, b, d, N), open(path + ".tmp", "wb")); os.replace(path + ".tmp", path)
    return V, b, d, N, cas, cerr
