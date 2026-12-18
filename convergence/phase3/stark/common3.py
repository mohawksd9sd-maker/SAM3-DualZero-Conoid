"""STARK run: rate check copied verbatim from sam3-s3s3-cone/checks/s3s3_pencil_check.py (rate_check, predicted)."""
import os, sys, math
from lean3 import *
HERE = os.path.dirname(os.path.abspath(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("RT", os.path.join(HERE, "..", "sam3-convergence", "engine", "checks", "s3s3_reptheory_core.py"))
RT = importlib.util.module_from_spec(spec); spec.loader.exec_module(RT)
def rate_check(op, lams, lam_fit=(1.0, 2.37, 5.0, 7.61)):
    D3, D4, Tp, M = L.pencil(op); T, tres = L.T_matrix(op)
    Lhs = np.hstack([D3(l) for l in lam_fit]); Rhs = -np.hstack([T @ D4(l) @ Tp for l in lam_fit])
    aT, *_ = np.linalg.lstsq(Lhs.T, Rhs.T, rcond=None); a = aT.T
    n2res = float(np.linalg.norm(a @ Lhs - Rhs) / max(np.linalg.norm(Rhs), 1e-300))
    nt = D3(1.0).shape[0]; nb = D4(1.0).shape[0]
    def Yr(lam):
        Zt = L.leftnull(D3(lam)); Zb = L.leftnull(D4(lam))
        return np.vstack([np.hstack([Zt, np.zeros((Zt.shape[0], nb))]), np.hstack([np.zeros((Zb.shape[0], nt)), Zb]), np.hstack([a, T])])
    gen = M(3.1416); rG = L.svals_rank(gen)[0]; kgen = gen.shape[1] - rG; rYg = L.svals_rank(Yr(3.1416))[0]
    out = dict(N2_residual=n2res, generic_kernel=kgen, generic_rankY=rYg, rates={})
    for lam in lams:
        Mx = M(lam); rM, gM = L.svals_rank(Mx); rY, gY = L.svals_rank(Yr(lam))
        out["rates"][f"{lam:.6f}"] = dict(lam=float(lam), kernel=Mx.shape[1] - rM, jump=Mx.shape[1] - rM - kgen, dimL=Mx.shape[0] - rM, rankY=rY,
                                          excess=Mx.shape[0] - rM - rY, H_ii=bool(rY == rYg), grey=bool(gM or gY))
    return out
def predicted(lab, lam, n):
    c = 1.5 * sum(x * (x + 2) for x in lab)
    if abs((lam + 3) * (lam + 4) - c) > 1e-9: return 0
    if c == 12 or c == 0: return None
    return n[2] - 2 * n[1]
