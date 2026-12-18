"""STARK run (Pulpit, Dec 12 2026). Generalised lean sector builder for ANY SU(2)^3 sector (a,b,c) on nearly Kahler S3xS3.
Same idea as engine/lean.py (validated there for (a,a,0)): Hom_H(W, Lambda^k m) only sees diagonal-SU(2) doubled spins <= 6, and rho(m)
moves the diagonal spin by <= 2, so the released operators (FL.homH_kron, FL.dmat) are reproduced on the h-invariant subspace of
diagonal doubled spin <= 8. Multiplicity > 1 of a diagonal spin is allowed here (orthonormal highest-weight vectors, then lowered)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sam3-convergence", "engine"))
import numpy as np, scipy.sparse as sp
from hdr import *
from nk_cp3 import fock
def _rep3(a, b, c):
    fa, da = fock(2, a); fb, db = fock(2, b); fc, dc = fock(2, c)
    Ia, Ib, Ic = sp.identity(da, format="csr"), sp.identity(db, format="csr"), sp.identity(dc, format="csr")
    def rho(X):
        return (sp.kron(sp.kron(sp.csr_matrix(fa(X[0:2, 0:2])), Ib), Ic) + sp.kron(sp.kron(Ia, sp.csr_matrix(fb(X[2:4, 2:4]))), Ic)
                + sp.kron(sp.kron(Ia, Ib), sp.csr_matrix(fc(X[4:6, 4:6])))).tocsr()
    def dg(x):
        return (sp.kron(sp.kron(sp.csr_matrix(fa(x)), Ib), Ic) + sp.kron(sp.kron(Ia, sp.csr_matrix(fb(x))), Ic)
                + sp.kron(sp.kron(Ia, Ib), sp.csr_matrix(fc(x)))).tocsr()
    return rho, dg, da * db * dc
def low_basis3(lab, smax=8):
    rho, dg, dim = _rep3(*lab)
    Hc = np.diag([1.0, -1.0]).astype(complex); Ec = np.array([[0, 1], [0, 0]], complex); Fc = Ec.T.copy()
    Hd, Ed, Fd = dg(Hc), dg(Ec), dg(Fc)
    w = np.real(Hd.diagonal()); cols = []; mult = {}
    for s in range(0, smax + 1, 2):
        idx = np.where(np.abs(w - s) < 1e-9)[0]
        if len(idx) == 0: continue
        Es = Ed[:, idx].toarray()
        _, sv, Vh = np.linalg.svd(Es)
        rk = int((sv > 1e-9 * max(1.0, sv.max() if sv.size else 1.0)).sum())
        hw = Vh[rk:].conj().T; mult[s] = hw.shape[1]
        for q in range(hw.shape[1]):
            v = np.zeros(dim, complex); v[idx] = hw[:, q]
            for _ in range(s + 1):
                cols.append(v / np.linalg.norm(v)); v = Fd @ v
    P = np.array(cols).T
    return P, rho, mult
def build_lean3(lab, smax=8):
    P, rho, mult = low_basis3(lab, smax)
    PH = P.conj().T
    comp = lambda X: PH @ (rho(X) @ P)
    Vr = {"m": [comp(X) for X in G.m], "h": [comp(X) for X in G.h], "dim": P.shape[1], "f": comp}
    inv_err = max(float(np.abs(rho(X) @ P - P @ comp(X)).max()) for X in G.h)
    orth_err = float(np.abs(PH @ P - np.eye(P.shape[1])).max())
    b = {k: FL.homH_kron(Vr, k) for k in range(6)}; d = {k: FL.dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    cas = 1.5 * sum(x * (x + 2) for x in lab)
    return dict(pq=tuple(lab), b=b, d=d, cas=cas, dim=int(np.prod([x + 1 for x in lab])), low_dim=P.shape[1], swap=None,
                inv_err=inv_err, orth_err=orth_err, diag_spin_mult=mult)
