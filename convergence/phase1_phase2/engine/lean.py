"""SAM-3 (originator: Shawn Dykes). Lean sector builder for the K-family (a,a,0) on nearly Kahler S3xS3.
H-equivariant maps W -> Lambda^k(m) only see the diagonal-SU(2) spins <= 6 (doubled) of W, and rho(m) moves the diagonal spin by at
most 2, so the released link operators (homH_kron, dmat) are reproduced on the h-invariant subspace W_low of diagonal spins <= 8.
Validated against the full released build for small a (numerics/validate_lean.json)."""
import numpy as np, scipy.sparse as sp
from hdr import *
from nk_cp3 import fock
def _rep(a):
    fa, da = fock(2, a); I = sp.identity(da, format="csr")
    def rho(X):
        return (sp.kron(sp.csr_matrix(fa(X[0:2, 0:2])), I) + sp.kron(I, sp.csr_matrix(fa(X[2:4, 2:4])))).tocsr()
    return fa, da, rho
def low_basis(a, smax=8):
    fa, da, rho = _rep(a)
    Hc = np.diag([1.0, -1.0]).astype(complex); Ec = np.array([[0, 1], [0, 0]], complex); Fc = Ec.T.copy()
    def dg(x): return sp.kron(sp.csr_matrix(fa(x)), sp.identity(da)) + sp.kron(sp.identity(da), sp.csr_matrix(fa(x)))
    Hd, Ed, Fd = dg(Hc).tocsr(), dg(Ec).tocsr(), dg(Fc).tocsr()
    w = np.real(Hd.diagonal()); cols = []
    for s in range(0, min(smax, 2 * a) + 1, 2):
        idx = np.where(np.abs(w - s) < 1e-9)[0]
        Es = Ed[:, idx].toarray()
        _, sv, Vh = np.linalg.svd(Es)
        rk = int((sv > 1e-9 * max(1.0, sv.max() if sv.size else 1.0)).sum())
        hw = Vh[rk:].conj().T
        assert hw.shape[1] == 1, (a, s, hw.shape)
        v = np.zeros(da * da, complex); v[idx] = hw[:, 0]
        for _ in range(s + 1):
            cols.append(v / np.linalg.norm(v)); v = Fd @ v
    return np.array(cols).T, rho
def build_lean(a, smax=8):
    P, rho = low_basis(a, smax)
    PH = P.conj().T
    comp = lambda X: PH @ (rho(X) @ P)
    Vr = {"m": [comp(X) for X in G.m], "h": [comp(X) for X in G.h], "dim": P.shape[1], "f": comp}
    inv_err = max(float(np.abs(rho(X) @ P - P @ comp(X)).max()) for X in G.h)
    b = {k: FL.homH_kron(Vr, k) for k in range(6)}; d = {k: FL.dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    return dict(pq=(a, a, 0), b=b, d=d, cas=3.0 * a * (a + 2), dim=(a + 1) ** 2, swap=None, inv_err=inv_err)
