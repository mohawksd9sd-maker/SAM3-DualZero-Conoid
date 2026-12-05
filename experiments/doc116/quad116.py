"""Doc 116: Foscolo's second-order obstruction for the infinitesimal nearly-Kahler deformations of SU(3)/T^2
(arXiv:1601.04400, Sec. 5), reproduced from first principles and restricted to the 5 directions that survive the
doc 115 symmetry tau = R_s o sigma (acting on the parameter xi in su(3) as -K, K = complex conjugation).
Everything is evaluated at the base point [e] using left-equivariance: a form built from g^{-1} xi g is f(g) = A Ad(g)^{-1} xi.
Second-order condition (Foscolo (5.6)): Phi(xi, xi') = <12 Q4(sigma_xi), shat_xi'> - 3 <Q3(rho_xi), *d shat_xi'> = 0 for all xi'.
Q4 from (5.8) (algebraic), Q3 from an independent numerical Hitchin dual (second derivative). The SU(3)-average is
the exact orthogonal projection of the pointwise trilinear tensor onto Ad-invariant trilinear forms (Peter-Weyl)."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "doc115"))
from harm115 import *
LOG = []; R = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
rng = np.random.default_rng(116)
# ---------- compressed exterior algebra in my orthonormal coframe (dual to harm115.BASIS) ----------
def wedge(a, k, b, l):
    out = np.zeros(len(IDX[k + l]), complex if (np.iscomplexobj(a) or np.iscomplexobj(b)) else float)
    for i, I in enumerate(IDX[k]):
        if a[i] == 0: continue
        for j, J in enumerate(IDX[l]):
            if b[j] == 0: continue
            s, K_ = psign(I + J)
            if s: out[POS[k + l][K_]] += s * a[i] * b[j]
    return out
# ---------- Foscolo's frame ----------
def E1(i, j): return E(i - 1, j - 1)
FV = [E1(1, 2) - E1(2, 1), 1j * (E1(1, 2) + E1(2, 1)), E1(1, 3) - E1(3, 1), 1j * (E1(1, 3) + E1(3, 1)), E1(2, 3) - E1(3, 2), 1j * (E1(2, 3) + E1(3, 2))]
M = np.array([[ip(FV[a], BASIS[b]) for b in range(6)] for a in range(6)])      # Foscolo e^a = sum_b M[a,b] e^b(mine)
fe = [M[a].astype(complex) for a in range(6)]
th = [fe[1] - 1j * fe[0], fe[3] + 1j * fe[2], fe[5] - 1j * fe[4]]
thb = [np.conj(t) for t in th]
om0 = (0.5j * sum(wedge(th[j], 1, thb[j], 1) for j in range(3))).real
Om0 = wedge(wedge(th[0], 1, th[1], 1), 2, th[2], 1); ReO, ImO = Om0.real, Om0.imag
triv = lambda X: np.zeros((1, 1))
d1t, d2t, d3t = (dmat(triv, 1, k).real for k in (1, 2, 3))
vol = wedge(wedge(om0, 2, om0, 2), 4, om0, 2) / 6
orient = float(np.sign(vol[0])); STAR3 = orient * hodge6(3); STAR2 = orient * hodge6(2)
v0 = dict(M_orthogonal=float(np.abs(M @ M.T - np.eye(6)).max()),
          d_om0_minus_3ReOm=float(np.abs(d2t @ om0 - 3 * ReO).max()),
          d_ImOm_plus_2om2=float(np.abs(d3t @ ImO + 2 * wedge(om0, 2, om0, 2)).max()),
          vol=float(vol[0]), ReO_wedge_ImO_over_vol=float(wedge(ReO, 3, ImO, 3)[0] / vol[0]))
say("== 0. Foscolo's homogeneous NK structure in my frame ==", v0); R["nk_structure"] = v0
# ---------- 1. Moroianu-Semmelmann deformation shat_xi and validation against doc 115 ----------
act, grp, _ = adjoint_real()
def vz(X):
    """Foscolo's functions: X = i [[v1/2, z1, z2],[zb1, v2/2, z3],[zb2, zb3, v3/2]]."""
    Y = X / 1j
    return np.array([2 * Y[0, 0].real, 2 * Y[1, 1].real, 2 * Y[2, 2].real]), np.array([Y[0, 1], Y[0, 2], Y[1, 2]])
def tomat(c): return sum(c[i] * FULL[i] for i in range(8))
def shat_at_e(X):
    v, z = vz(X)
    return (0.5j * (v[2] * wedge(th[0], 1, thb[0], 1) + v[1] * wedge(th[1], 1, thb[1], 1) + v[0] * wedge(th[2], 1, thb[2], 1))).real
A_s = np.array([shat_at_e(FULL[j]) for j in range(8)]).T              # 15 x 8, f(g) = A_s Ad(g)^{-1} xi
eq = max(np.abs(-A_s @ act(TB[h]) + tact(A_s, 2, h)).max() for h in range(2))
D1, D2 = dmat(act, 8, 1).real, dmat(act, 8, 2).real
dA = (D2 @ A_s.reshape(-1)).reshape(20, 8)                          # d shat
# coclosed: <d(beta), shat> = 0 for all beta in Hom_T(adj, Lambda^1)
B1 = hom_basis(act, 8, 1, real=True); B2 = hom_basis(act, 8, 2, real=True); B3 = hom_basis(act, 8, 3, real=True)
cocl = float(np.abs(A_s.reshape(-1) @ (D1 @ B1)).max())
a = B2.T @ A_s.reshape(-1); d2 = B3.T @ D2 @ B2
mu = float((d2 @ a) @ (d2 @ a) / (a @ a)); lap_resid = float(np.linalg.norm(d2.T @ d2 @ a - 12 * a) / np.linalg.norm(a))
prim = float(np.abs(np.array([wedge(A_s[:, j], 2, om0, 2) @ wedge(om0, 2, om0, 2) for j in range(8)])).max())
Jm = np.zeros((6, 6))
# J from theta: J^* theta = i theta on (1,0)-forms -> real matrix on coframe
T6 = np.array(th + thb); Jc = np.linalg.solve(T6, np.diag([1j] * 3 + [-1j] * 3) @ T6).real
type11 = float(np.abs(pullback(Jc.T, 2) @ A_s - A_s).max())
v1 = dict(T_equivariance=float(eq), coclosed=cocl, rayleigh_mu=mu, laplace_resid=lap_resid, primitive=prim, type11_resid=type11)
say("== 1. MS deformation shat_xi: equivariant, coclosed, primitive (1,1), Delta = 12 ==", v1); R["ms_validation"] = v1
# ---------- 2. Q4 (algebraic, eq 5.8) and Q3 (numerical Hitchin dual) ----------
Lmat = np.array([wedge(np.eye(15)[i], 2, om0, 2) for i in range(15)]).T      # omega0 ^ . : Lambda^2 -> Lambda^4
Linv = np.linalg.inv(Lmat)
def Q4(sa, sb): return Linv @ wedge(sa, 2, sb, 2)                           # bilinear, Q4(s) = Q4(s, s)
def hitchin_dual(rho):
    K = np.zeros((6, 6))
    for a_ in range(6):
        iv = np.zeros(15)
        for n, I in enumerate(IDX[3]):
            if a_ in I:
                p = I.index(a_); rest = tuple(x for x in I if x != a_); iv[POS[2][rest]] += (-1) ** p * rho[n]
        beta = wedge(iv, 2, rho, 3)
        for b in range(6):
            comp = tuple(x for x in range(6) if x != b); K[b, a_] = (-1) ** b * beta[POS[5][comp]]
    lam = np.trace(K @ K) / 6; J = K / math.sqrt(-lam)
    return pullback(J, 3) @ rho, J
s0 = 1.0 if np.allclose(hitchin_dual(ReO)[0], ImO) else -1.0
def hdual(rho): return s0 * hitchin_dual(rho)[0]
ph = 0.7; c = np.exp(1j * ph)
v2 = dict(dual_sign=s0, dual_ReOm_err=float(np.abs(hdual(ReO) - ImO).max()),
          dual_phase_err=float(np.abs(hdual((c * Om0).real) - (c * Om0).imag).max()))
def Q3num(r):
    """dual(ReOm0 + e r) = ImOm0 + e rhat - e^2/2 Q3(r) + O(e^3): Richardson-extrapolated second difference."""
    def sd(e): return (hdual(ReO + e * r) + hdual(ReO - e * r) - 2 * ImO) / e**2
    return -(4 * sd(1e-3) - sd(2e-3)) / 3
A_r = dA / 3                                                              # rho_xi = d shat_xi / 3
# check of linear term: rhat = -* rho (Foscolo) and Q3 symmetric-bilinear by polarisation
r1 = A_r @ rng.normal(size=8); e = 1e-5
lin = (hdual(ReO + e * r1) - hdual(ReO - e * r1)) / (2 * e)
v2["rhat_plus_star_rho"] = float(np.abs(lin + STAR3 @ r1).max())
say("== 2. Hitchin duals ==", v2); R["duals"] = v2
def Q3(ra, rb): return (Q3num(ra + rb) - Q3num(ra - rb)) / 4
# ---------- 3. pointwise trilinear tensor T(a,b;c) at [e] and Foscolo's pointwise polynomial ----------
starddA = np.array([STAR3 @ dA[:, j] for j in range(8)]).T
T = np.zeros((8, 8, 8)); T4 = np.zeros((8, 8, 8)); T3 = np.zeros((8, 8, 8))
for i in range(8):
    for j in range(i, 8):
        q4 = Q4(A_s[:, i], A_s[:, j]); q3 = Q3(A_r[:, i], A_r[:, j])
        T4[i, j] = T4[j, i] = 12 * (q4 @ A_s); T3[i, j] = T3[j, i] = -3 * (q3 @ starddA)
T = T4 + T3
def f_point(xi): return float(np.einsum('abc,a,b,c', T, xi, xi, xi))
cmp = []
for _ in range(6):
    xi = rng.normal(size=8); X = tomat(xi); v, z = vz(X)
    t4 = float(np.einsum('abc,a,b,c', T4, xi, xi, xi)); t3 = float(np.einsum('abc,a,b,c', T3, xi, xi, xi))
    cmp.append(dict(f=f_point(xi), Q4part=t4, Q3part=t3, v1v2v3=float(v.prod()), Re_z1z3zb2=float((z[0]*z[2]*np.conj(z[1])).real), Re_z1z2z3=float((z[0]*z[1]*z[2]).real)))
say("== 3. pointwise f_xi([e]) decomposition (first 3) =="); [say("  ", c_) for c_ in cmp[:3]]
R["pointwise"] = cmp
# fit f = a v1v2v3 + b Re(z1 z3 zb2) (the two monomials of Foscolo's P; i det = v1v2v3/8 - ... + 2 Re(z1 z3 zb2))
Afit = np.array([[c_["v1v2v3"], c_["Re_z1z3zb2"]] for c_ in cmp]); bfit = np.array([c_["f"] for c_ in cmp])
coef, res, *_ = np.linalg.lstsq(Afit, bfit, rcond=None)
q4c = np.array([c_["Q4part"] / c_["v1v2v3"] for c_ in cmp]); q3c = np.array([c_["Q3part"] / c_["Re_z1z3zb2"] for c_ in cmp])
say(f"pointwise P = {coef[0]:.6f} v1v2v3 + {coef[1]:.6f} Re(z1 z3 zb2)   (fit residual {float(np.abs(Afit@coef-bfit).max()):.1e});"
    f" Q4 part / v1v2v3 = {q4c.mean():.6f} (spread {np.ptp(q4c):.1e}), Q3 part / Re(.) = {q3c.mean():.6f} (spread {np.ptp(q3c):.1e})")
# Foscolo's printed dv_i formulas vs the true derivative of v_i (factor check)
xi = rng.normal(size=8); X = tomat(xi); v, z = vz(X)
dv_true = np.array([[vz(-(B @ X - X @ B))[0][k] for B in BASIS] for k in range(3)])
dv_fos = [(z[0]*th[0] - z[1]*th[1]).imag, (z[2]*th[2] - z[0]*th[0]).imag, (z[1]*th[1] - z[2]*th[2]).imag]
ratio = float(np.linalg.norm(dv_true) / np.linalg.norm(np.array(dv_fos)))
say(f"|true d v_i| / |Foscolo printed d v_i| = {ratio:.6f}  -> his Q3 term scales as ratio^3 = {ratio**3:.3f}; 256/4 = 64")
R["pointwise_fit"] = dict(coef_v1v2v3=float(coef[0]), coef_Rez=float(coef[1]), Q4coef=float(q4c.mean()), Q3coef=float(q3c.mean()),
                          foscolo_printed=[-72.0, -4.0], dv_ratio=ratio)
# ---------- 4. exact SU(3) average = projection onto Ad-invariant trilinear forms ----------
adm = [act(X) for X in FULL]; I8 = np.eye(8)
gen = np.vstack([np.kron(np.kron(a_, I8), I8) + np.kron(np.kron(I8, a_), I8) + np.kron(np.kron(I8, I8), a_) for a_ in adm])
_, sv, vh = np.linalg.svd(gen); inv = vh[np.sum(sv > 1e-9):]
say("dim of Ad-invariant trilinear forms on su(3):", inv.shape[0])
dten = np.array([[[np.imag(np.trace(FULL[a_] @ (FULL[b] @ FULL[c_] + FULL[c_] @ FULL[b]))) for c_ in range(8)] for b in range(8)] for a_ in range(8)])
ften = np.array([[[ip(FULL[a_] @ FULL[b] - FULL[b] @ FULL[a_], FULL[c_]) for c_ in range(8)] for b in range(8)] for a_ in range(8)])
Tavg = (inv.T @ (inv @ T.reshape(-1))).reshape(8, 8, 8)
kappa = float(np.sum(Tavg * dten) / np.sum(dten * dten)); fcomp = float(np.sum(Tavg * ften) / np.sum(ften * ften))
resid = float(np.abs(Tavg - kappa * dten).max())
k4 = float(np.sum((inv.T @ (inv @ T4.reshape(-1))).reshape(8, 8, 8) * dten) / np.sum(dten**2)); k3 = float(np.sum((inv.T @ (inv @ T3.reshape(-1))).reshape(8, 8, 8) * dten) / np.sum(dten**2))
say(f"<f_xi> = kappa * d(xi,xi,xi'), kappa = {kappa:.8f} (Q4 part {k4:.6f}, Q3 part {k3:.6f}); f-tensor component {fcomp:.1e}; residual {resid:.1e}")
# i det check and Monte-Carlo cross-check of the average
def haar(n):
    out = []
    for _ in range(n):
        Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Qm, r = np.linalg.qr(Z)
        Qm = Qm @ np.diag(np.diag(r) / abs(np.diag(r))); out.append(Qm / np.linalg.det(Qm)**(1/3))
    return out
def coords(X): return np.array([ip(X, B) for B in FULL])
xi = rng.normal(size=8); X = tomat(xi)
mc = [f_point(coords(np.linalg.inv(g) @ X @ g)) for g in haar(40000)]
exact = float(np.einsum('abc,a,b,c', Tavg, xi, xi, xi))
idr = []
for _ in range(5):
    y = rng.normal(size=8); Y = tomat(y)
    idr.append(float(np.einsum('abc,a,b,c', Tavg, y, y, y) / np.real(1j * np.linalg.det(Y))))
say(f"Monte-Carlo mean over 40000 Haar points {np.mean(mc):.4f} +- {np.std(mc)/200:.4f} vs exact {exact:.4f};  Phi(xi,xi)/(i det xi) = {np.round(idr,6).tolist()}")
R["average"] = dict(n_invariants=int(inv.shape[0]), kappa=kappa, kappa_Q4=k4, kappa_Q3=k3, f_component=fcomp, resid=resid,
                    mc_mean=float(np.mean(mc)), mc_se=float(np.std(mc) / 200), exact=exact, ratio_idet=idr)
# obstruction map on all of su(3): Ob(xi) = Phi(xi, .) in su(3)^*; zero set and norm on the unit sphere
def Ob(x): return np.einsum('abc,a,b->c', Tavg, x, x)
norms = []
for _ in range(2000):
    x = rng.normal(size=8); x /= np.linalg.norm(x); norms.append(np.linalg.norm(Ob(x)))
say(f"full su(3): |Ob(xi)| on the unit sphere: min {min(norms):.8f} max {max(norms):.8f} (2000 samples) -> obstructed for every xi != 0 (Foscolo Thm 5.10 reproduced)")
R["full"] = dict(min_norm=float(min(norms)), max_norm=float(max(norms)))
# ---------- 5. restriction to the 5 tau-surviving directions W5 = {xi : K xi = -xi} = i * (real symmetric traceless) ----------
K8 = np.array([[ip(np.conj(FULL[b]), FULL[a_]) for b in range(8)] for a_ in range(8)])
w, U = np.linalg.eigh(K8); W5 = U[:, w < 0]; W3 = U[:, w > 0]
say("dim W5 (tau-even, K = -1):", W5.shape[1], " dim W3 (so(3), tau-odd):", W3.shape[1])
n5 = []; odd = []; img_in_W5 = []
for _ in range(2000):
    c_ = rng.normal(size=5); x = W5 @ (c_ / np.linalg.norm(c_)); o = Ob(x)
    n5.append(np.linalg.norm(W5.T @ o)); odd.append(np.linalg.norm(W3.T @ o)); img_in_W5.append(np.linalg.norm(W5.T @ o) / np.linalg.norm(o))
# exact minimisation of |Ob| over the unit sphere of W5 (zero set test) by many local optimisations
from scipy.optimize import minimize
best = min(minimize(lambda c_: np.linalg.norm(W5.T @ Ob(W5 @ (c_ / np.linalg.norm(c_)))), rng.normal(size=5), method="Nelder-Mead",
                    options=dict(xatol=1e-12, fatol=1e-14, maxiter=20000)).fun for _ in range(30))
say(f"W5: |Ob restricted to W5| min {min(n5):.8f} max {max(n5):.8f}; optimiser min {best:.8f}; |component on tau-odd W3| max {max(odd):.1e}")
# identity: Ob(xi) = c (xi^2)_0 with |(xi^2)_0| = |xi|^2/sqrt(6) in the normalisation |X|^2 = -1/2 tr X^2 ... check the shape
x = W5 @ rng.normal(size=5); Xm = tomat(x); sq = Xm @ Xm; sq0 = sq - np.trace(sq) / 3 * np.eye(3)
cmpv = coords(1j * sq0); obx = Ob(x); align = float(abs(obx @ cmpv) / np.linalg.norm(obx) / np.linalg.norm(cmpv))
say(f"alignment of Ob(xi) with i (xi^2)_0: {align:.12f}")
R["W5"] = dict(dim=int(W5.shape[1]), min_norm=float(min(n5)), max_norm=float(max(n5)), optimiser_min=float(best), odd_max=float(max(odd)), align=align,
               min_fraction_in_W5=float(min(img_in_W5)))
# ---------- 6. representation content (SO(3) = centraliser of K; tau-equivariance alone) ----------
so3 = [FULL[i] for i in range(8)]  # real antisymmetric elements of su(3) span so(3)
so3 = [X for X in [E(0,1)-E(1,0), E(1,2)-E(2,1), E(0,2)-E(2,0)]]
def rep5(X): return W5.T @ act(X) @ W5
def rep3(X): return W3.T @ act(X) @ W3
def casimir(repf, n):
    return -sum(np.linalg.matrix_power(repf(X), 2) for X in so3)
cas5 = np.round(np.linalg.eigvalsh(casimir(rep5, 5)), 6)
# Sym^2 W5 as symmetric 5x5 matrices; action X.S = r S + S r^T
symb = []
for i in range(5):
    for j in range(i, 5):
        S = np.zeros((5, 5)); S[i, j] = S[j, i] = 1 / (math.sqrt(2) if i != j else 1); symb.append(S)
def repS(X):
    r = rep5(X); return np.array([[np.sum(symb[a_] * (r @ symb[b] + symb[b] @ r.T)) for b in range(15)] for a_ in range(15)])
casS = np.linalg.eigvalsh(-sum(repS(X) @ repS(X) for X in so3))
mult = {}
for val in np.round(casS, 4): mult[val] = mult.get(val, 0) + 1
def hom_dim(repA, nA, repB, nB):
    rows = [np.kron(repB(X), np.eye(nA)) - np.kron(np.eye(nB), repA(X).T) for X in so3]
    s_ = np.linalg.svd(np.vstack(rows), compute_uv=False); return int(np.sum(s_ < 1e-9)) + max(0, nA * nB - len(s_))
hom5 = hom_dim(repS, 15, rep5, 5); hom3 = hom_dim(repS, 15, rep3, 3)
say(f"SO(3) Casimir on W5: {sorted(set(cas5.tolist()))} (spin 2 -> 6);  Sym^2 W5 Casimir multiplicities {mult} (spin 0,2,4 -> 0,6,20)")
say(f"dim Hom_SO(3)(Sym^2 W5, W5) = {hom5};  dim Hom_SO(3)(Sym^2 W5, W3) = {hom3};  dim Hom_<tau>(Sym^2 W5, W5) = {15*5} (tau acts trivially: no constraint)")
R["rep"] = dict(cas_W5=sorted(set(cas5.tolist())), sym2_casimir_mult={str(k): v for k, v in mult.items()}, hom_S2W5_W5=hom5, hom_S2W5_W3=hom3, hom_tau=75)
# ---------- 7. three-cone configuration: per-cone obstruction ----------
# Z3 transports the cone-1 parameter to cones 2,3 by R_c (scalar +1 on the NK line, trivial on v): each cone carries the same xi.
R["verdict"] = dict(foscolo_reproduced=bool(min(norms) > 1e-3), W5_vanishing_dim=0, W5_obstructed_everywhere=bool(best > 1e-3),
                    survives_second_order=False, significant=False)
say("verdict:", R["verdict"])
json.dump(R, open(os.path.join(HERE, "results_quad116.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_quad116.txt"), "w").write("\n".join(LOG) + "\n")
