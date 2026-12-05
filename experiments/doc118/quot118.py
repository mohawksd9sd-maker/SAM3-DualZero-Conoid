"""Doc 118, part B (route 1): finite quotients of the nearly-Kahler flag SU(3)/T^2.
Aut(F3, NK, phi_C) = PSU(3) x| {R_c^k, R_s sigma} (left translations, right Weyl action, conjugation).  We test which finite
subgroups act freely (fixed-point search on the flag), and on the quotient count the surviving rate-0 NK obstructions (8),
rate -0.228 gauge modes (16), H^2 flux modes (2) and b2 (the number of C-field U(1)s, Acharya-Witten's chiral charges)."""
import json, math, os, sys
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "doc115"))
from harm115 import *
rng = np.random.default_rng(118)
w3 = np.exp(2j * np.pi / 3)
def P3(i, j, k):
    M = np.zeros((3, 3)); M[0, i] = M[1, j] = M[2, k] = 1; return M
n_c = P3(1, 2, 0).astype(complex); n_s = -P3(1, 0, 2).astype(complex)
# ---- (a) coset eigenvalues: g^{-1} h g in n T has a fixed point criterion ----
cos_c = []; cos_s = []
for _ in range(200):
    a, b = rng.uniform(0, 2 * np.pi, 2); t = np.diag(np.exp(1j * np.array([a, b, -a - b])))
    cos_c.append(np.sort_complex(np.round(np.linalg.eigvals(n_c @ t), 10)))
    cos_s.append(np.round(np.abs(np.linalg.eigvals(n_s @ t)), 10))
cos_c_const = float(max(np.abs(np.array(cos_c) - cos_c[0]).max(), 0))
# ---- (b) fixed-point search ----
def act_on(gamma, g):
    kind, h, n = gamma
    x = np.conj(g) if kind == "sigma" else g
    return h @ x @ n
def dist(g, gamma):
    y = act_on(gamma, g); return float(sum(1 - abs(np.vdot(g[:, i], y[:, i]))**2 for i in range(3)))
gens = FULL
def search(gamma, starts=40):
    best = 9
    for _ in range(starts):
        Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); g0, _ = np.linalg.qr(Z)
        f = lambda a: dist(expm(sum(a[i] * gens[i] for i in range(8))) @ g0, gamma)
        r = minimize(f, rng.normal(size=8) * 0.1, method="BFGS", options=dict(gtol=1e-12))
        best = min(best, r.fun)
    return best
zeta = np.exp(-2j * np.pi / 9)
h1 = zeta * np.diag([1, 1, w3])                       # h1^3 central, h1 not conjugate to diag(1,w,w^2)
T3 = np.diag([1, w3, w3**2]); I3 = np.eye(3, dtype=complex)
cands = {"R_c": ("l", I3, n_c), "L_h1 R_c": ("l", h1, n_c), "L_T3 R_c": ("l", T3, n_c), "L_T3 (Heisenberg elt)": ("l", T3, I3),
         "L_Pc (Heisenberg elt)": ("l", n_c, I3), "R_s sigma": ("sigma", I3, n_s), "L_h R_s sigma (h hbar=1)": None}
Zr = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Qm, _ = np.linalg.qr(Zr); Qm = Qm / np.linalg.det(Qm)**(1/3)
cands["L_h R_s sigma (h hbar=1)"] = ("sigma", Qm @ Qm.T, n_s)
fixed = {k: search(v) for k, v in cands.items()}
# ---- (c) surviving modes on the quotient ----
act, grp, _ = adjoint_real()
B1, B2, B3 = (hom_basis(act, 8, k, real=True) for k in (1, 2, 3))
D1, D2 = dmat(act, 8, 1).real, dmat(act, 8, 2).real
d1 = B2.T @ D1 @ B1; d2 = B3.T @ D2 @ B2
_, s_, vh = np.linalg.svd(d1.T); Q = vh[np.sum(s_ > 1e-9):].T
w, v = np.linalg.eigh(Q.T @ d2.T @ d2 @ Q)
modes = [(B2 @ Q @ v[:, i]).reshape(15, 8) for i in range(len(w))]
nk = [modes[i] for i in range(len(w)) if abs(w[i] - 12) < 1e-8]; gauge = [modes[i] for i in range(len(w)) if abs(w[i] - 10.456) < 1e-2]
def Rn(n, A, k=2):
    ni = np.linalg.inv(n); return pullback(admat(ni), k) @ A @ grp(ni).real
def line_rep(n, basis):
    return np.array([[np.sum(Rn(n, a) * b) for a in basis] for b in basis]) / np.sum(basis[0] * basis[0])
G_nk = line_rep(n_c, nk); G_g = line_rep(n_c, gauge)
def Ad8(h): return np.array([[ip(h @ b @ np.linalg.inv(h), a) for b in FULL] for a in FULL])
def fixdim(M): return int(np.sum(np.linalg.svd(M - np.eye(M.shape[0]), compute_uv=False) < 1e-9))
# H^2 (V trivial harmonic 2-forms) and R_c action
triv = lambda X: np.zeros((1, 1))
Bt2 = hom_basis(triv, 1, 2, real=True); d2t = dmat(triv, 1, 2).real
H2 = Bt2 @ np.linalg.svd(d2t @ Bt2)[2][np.sum(np.linalg.svd(d2t @ Bt2)[1] > 1e-9):].T
G_H2 = H2.T @ pullback(admat(np.linalg.inv(n_c)), 2) @ H2
quot = {}
for name, h in [("Gamma0 = <R_c>", I3), ("Gamma1 = <L_h1 R_c>", h1)]:
    A8 = Ad8(h)
    quot[name] = dict(NK=fixdim(np.kron(G_nk, A8)), gauge=fixdim(np.kron(G_g, A8)), H2_flux=fixdim(G_H2), b2=fixdim(G_H2), scaling=1)
R = dict(coset_c_eigs_const=cos_c_const, coset_c_eigs=[str(x) for x in cos_c[0]], coset_s_abs_eigs_example=cos_s[0].tolist(),
         fixed_point_min_dist=fixed, R_c_on_NK_line=G_nk.tolist(), R_c_on_gauge_trace=float(np.trace(G_g)), R_c_on_H2_trace=float(np.trace(G_H2)),
         quotients=quot, h1_cubed_central=float(np.abs(np.linalg.matrix_power(h1, 3) - np.linalg.matrix_power(h1, 3)[0, 0] * I3).max()))
if __name__ == "__main__":
    print(json.dumps(R, indent=1, default=str))
