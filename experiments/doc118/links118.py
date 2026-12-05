"""Doc 118, part A: the three homogeneous nearly-Kahler links CP^3, SU(3)/T^2, S^3xS^3 built by one engine (harmG).
For each: NK validation, Betti numbers b2, b3 (invariant harmonic forms), and the rate-0 / KL-window obstruction count:
coclosed primitive (1,1) Laplace eigenforms gamma with eigenvalue mu in (0,12] (Kim-Lotay/Karigiannis-Lotay m_Sigma)."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from harmG import *
from scipy.linalg import null_space, expm
def E(i, j, n=3): M = np.zeros((n, n), complex); M[i, j] = 1; return M
w3 = np.exp(2j * np.pi / 3)
def build():
    sp = {}
    g = []
    for i in range(3):
        for j in range(i + 1, 3): g += [E(i, j) - E(j, i), 1j * (E(i, j) + E(j, i))]
    k = [1j * np.diag([1, -1, 0]), 1j * np.diag([0, 1, -1])]
    s3 = np.diag([1, w3, w3**2]); sp["F3"] = HSpace(g + k, k, lambda X: s3 @ X @ np.linalg.inv(s3), "SU(3)/T^2")
    Om = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    basis = [Z for i in range(4) for j in range(4) for Z in (E(i, j, 4), 1j * E(i, j, 4))]
    vec = lambda X: np.concatenate([X.real.ravel(), X.imag.ravel()])
    A = np.array([np.concatenate([vec(Z + Z.conj().T), vec(Z.T @ Om + Om @ Z)]) for Z in basis]).T
    ns = null_space(A); sp2 = [sum(ns[a, c] * basis[a] for a in range(32)) for c in range(ns.shape[1])]
    e1 = np.array([1, 0, 0, 0]); cons = []
    for X in sp2:
        v = X @ e1; cons.append(np.concatenate([[v[0].real], v[1:].real, v[1:].imag]))
    kk = null_space(np.array(cons).T); kB = [sum(kk[a, c] * sp2[a] for a in range(10)) for c in range(kk.shape[1])]
    ipf = lambda A_, B_: float(np.real(-0.5 * np.trace(A_ @ B_))); kO = orthobasis(kB, ipf)
    Mc = np.vstack([np.array([[ipf(H @ Y - Y @ H, Z) for Z in kO] for Y in kO]).T.ravel() for H in kO]).T
    cz = null_space(Mc); H = sum(cz[a, 0] * kO[a] for a in range(4))
    P = lambda X: X - sum(ipf(X, B) * B for B in kO); mO = orthobasis([P(X) for X in sp2], ipf)
    adH = np.array([[ipf(H @ Y - Y @ H, Z) for Y in mO] for Z in mO]); H = H / np.abs(np.linalg.eigvals(adH).imag).min()
    sC = expm(2 * np.pi * H / 3); sp["CP3"] = HSpace(sp2, kB, lambda X: sC @ X @ np.linalg.inv(sC), "CP^3")
    sp["CP3"].Om4 = Om
    def blk(X, i):
        M = np.zeros((6, 6), complex); M[2*i:2*i+2, 2*i:2*i+2] = X; return M
    su2 = [np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]
    gS = [blk(X, i) for i in range(3) for X in su2]; kS = [sum(blk(X, i) for i in range(3)) for X in su2]
    Pc = np.zeros((6, 6))
    for i in range(3): Pc[2*((i+1) % 3):2*((i+1) % 3)+2, 2*i:2*i+2] = np.eye(2)
    sp["S3S3"] = HSpace(gS, kS, lambda X: Pc @ X @ Pc.T, "S^3xS^3"); sp["S3S3"].blk = blk
    return sp
def nk_check(S):
    om = S.omega(); ReO = S.dtriv(2) @ om / 3; ImO = pullback(S.J, 3) @ ReO
    vol = wedge(wedge(om, 2, om, 2), 4, om, 2) / 6
    return dict(scale=S.s, dIm_plus_2om2=float(np.abs(S.dtriv(3) @ ImO + 2 * wedge(om, 2, om, 2)).max()),
                ReO_norm2=float(ReO @ ReO), ReO_ImO_over_vol=float(wedge(ReO, 3, ImO, 3)[0] / vol[0]),
                J2=float(np.abs(S.J @ S.J + np.eye(6)).max()), om=om, ReO=ReO, ImO=ImO)
def betti(S):
    out = {}
    B = {k: S.hom_basis(trivial, 1, k, real=True) for k in range(5)}
    for k in (1, 2, 3):
        dk = S.dtriv(k); dkm = S.dtriv(k - 1)
        Z = B[k]  # invariant k-forms (columns, ambient coords)
        if Z.shape[1] == 0: out[k] = 0; continue
        closed = null_space(dk @ Z)                        # coefficients of closed invariant forms
        if closed.shape[1] == 0: out[k] = 0; continue
        C_ = Z @ closed
        # coclosed: orthogonal to d(invariant (k-1)-forms)
        ex = dkm @ B[k - 1] if B[k - 1].shape[1] else np.zeros((len(Z), 0))
        if ex.shape[1]:
            harm = null_space(ex.T @ C_); out[k] = int(harm.shape[1])
        else: out[k] = int(C_.shape[1])
    return out
def projectors(S):
    om = S.omega(); PJ = pullback(S.J, 2)
    Pom = np.outer(om, om) / (om @ om); P11 = (np.eye(15) + PJ) / 2
    return Pom, (np.eye(15) - PJ) / 2, P11 - Pom
def spectrum(S, act, dim, mu_max=30.0):
    Pom, P20, P110 = projectors(S)
    B1, B2, B3 = (S.hom_basis(act, dim, k) for k in (1, 2, 3))
    if B2.shape[1] == 0: return []
    D1, D2 = S.dmat(act, dim, 1), S.dmat(act, dim, 2)
    if B1.shape[1]:
        d1 = B2.conj().T @ D1 @ B1; _, sv, vh = np.linalg.svd(d1.conj().T); Q = vh[np.sum(sv > 1e-9):].conj().T
    else: Q = np.eye(B2.shape[1])
    if Q.shape[1] == 0: return []
    d2 = B3.conj().T @ D2 @ B2 if B3.shape[1] else np.zeros((0, B2.shape[1]))
    L = Q.conj().T @ d2.conj().T @ d2 @ Q; w, v = np.linalg.eigh((L + L.conj().T) / 2)
    Pbig = np.kron(np.eye(15) - P110, np.eye(dim))           # ambient: (form index, V index) row-major
    out = []; used = np.zeros(len(w), bool)
    for i in range(len(w)):
        if used[i] or w[i] > mu_max: continue
        sel = np.isclose(w, w[i], atol=1e-7); used |= sel
        Vs = B2 @ Q @ v[:, sel]                               # ambient eigenspace
        sv = np.linalg.svd(Pbig @ Vs, compute_uv=False); gam = int(np.sum(sv < 1e-8)) + max(0, Vs.shape[1] - len(sv))
        A = Vs[:, 0].reshape(15, dim); fr = np.array([np.linalg.norm(P @ A)**2 for P in (Pom, P20, P110)])
        out.append(dict(mu=float(w[i]), mult=int(sel.sum()), gamma_mult=gam, types=(fr / fr.sum()).round(4).tolist()))
    return out
def reps(key, S):
    """small irreps: returns list of (label, act, dim, casimir)."""
    out = [("trivial", trivial, 1, 0.0)]
    if key == "F3":
        d = lambda X: X; db = lambda X: np.conj(X)
        for p, q in [(1, 0), (1, 1), (2, 0), (3, 0), (2, 1), (2, 2), (4, 1)]:
            act0 = tensor(sym_power(d, p), sym_power(db, q)) if q else sym_power(d, p)
            if p == 0: act0 = sym_power(db, q)
            a, dim, cas = top_component(S, act0); out.append((f"({p},{q})", a, dim, cas))
    elif key == "CP3":
        d = lambda X: X
        idx2 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        def lam2(X):
            M = np.zeros((6, 6), complex)
            for b, (i, j) in enumerate(idx2):
                for a_, (k, l) in enumerate(idx2):
                    M[a_, b] = X[k, i] * (l == j) - X[l, i] * (k == j) + X[l, j] * (k == i) - X[k, j] * (l == i)
            return M
        for p, q in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (4, 0)]:
            if p and q: act0 = tensor(sym_power(d, p), sym_power(lam2, q))
            elif p: act0 = sym_power(d, p)
            else: act0 = sym_power(lam2, q)
            a, dim, cas = top_component(S, act0); out.append((f"({p},{q})", a, dim, cas))
    else:
        for abc in [(1, 1, 0), (1, 0, 1), (0, 1, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 2), (1, 2, 1), (2, 1, 1),
                    (2, 2, 0), (2, 0, 2), (0, 2, 2), (2, 2, 2), (3, 1, 0), (1, 1, 1), (3, 3, 0), (4, 0, 0), (1, 1, 4), (3, 1, 2)]:
            def mk(abc=abc):
                acts = [sym_power((lambda i: (lambda X: X[2*i:2*i+2, 2*i:2*i+2]))(i), n) for i, n in enumerate(abc) if n]
                a = acts[0]
                for b in acts[1:]: a = tensor(a, b)
                return a
            if sum(abc) % 2: continue
            a = mk(); dim = a(S.K[0]).shape[0]; cas = float(np.real(np.linalg.eigvalsh((S.casimir(a) + S.casimir(a).conj().T) / 2).max()))
            out.append((str(abc), a, dim, cas))
    return out
def run():
    res = {}; sp = build()
    for key, S in sp.items():
        nk = nk_check(S); b = betti(S)
        rows = []; gam12 = 0; gam_low = 0; window = []
        for lab, a, dim, cas in reps(key, S):
            spec = spectrum(S, a, dim)
            for m in spec:
                lam = (-7 + math.sqrt(1 + 4 * max(m["mu"], 0))) / 2
                rows.append(dict(rep=lab, dimV=dim, casimir=round(cas, 6), **m, lam=round(lam, 6)))
                if m["gamma_mult"] and 1e-6 < m["mu"] < 12 - 1e-6: gam_low += m["gamma_mult"] * dim
                if m["gamma_mult"] and abs(m["mu"] - 12) < 1e-6: gam12 += m["gamma_mult"] * dim
                if -3 < lam <= 1e-9 and m["mu"] > 1e-6: window.append((lab, round(m["mu"], 4), round(lam, 4), m["mult"] * dim, m["gamma_mult"] * dim))
        res[key] = dict(name=S.name, nk={k: v for k, v in nk.items() if k not in ("om", "ReO", "ImO")}, b2=b[2], b3=b[3],
                        gamma_mu12_complexdim=gam12, gamma_mu_in_0_12=gam_low, window=window, rows=rows)
    return res, sp
if __name__ == "__main__":
    res, _ = run()
    for k, v in res.items():
        print(k, v["name"], v["nk"], "b2", v["b2"], "b3", v["b3"], "gamma@12", v["gamma_mu12_complexdim"], "gamma(0,12)", v["gamma_mu_in_0_12"])
        print("   window (-3,0]:", v["window"])
        for r in v["rows"]:
            if r["mu"] < 20: print("     ", r)
