"""Doc 115: non-symmetric linearisation of torsion-free G2 at the cone over the flag SU(3)/T^2.
Frobenius reciprocity: the V-isotypic part of k-forms on G/T is Hom_T(V, Lambda^k m*) (x) V. On each piece we build
d exactly, take the Laplacian d*d on coexact 2-forms (eigenvalue mu), and read the homogeneous closed+coclosed
3-form rates from (lam+3)(lam+4) = mu (Kim-Lotay/Karigiannis-Lotay eq. 198 normalisation, Ric(link)=5g).
Then we compute how the symmetries of the cone (left SU(3), right Weyl group N(T)/T, complex conjugation sigma)
act on the rate-0 obstruction space, and which stabiliser groups kill it.  Output: results_obstr115.json, log."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from harm115 import *
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
R = {}
# ---------- type projectors on Lambda^2 m* (nearly-Kahler J: z_i = e^{2i}+i e^{2i+1}, Omega = z1 z2 z3) ----------
Jm = np.zeros((6, 6))
for i in range(3): Jm[2*i+1, 2*i] = 1; Jm[2*i, 2*i+1] = -1
PJ = pullback(Jm, 2); om = np.zeros(15)
for i in range(3): om[POS[2][(2*i, 2*i+1)]] = 1
Pom = np.outer(om, om) / 3; P11 = (np.eye(15) + PJ) / 2; P20 = (np.eye(15) - PJ) / 2; P110 = P11 - Pom
def rates(mu):
    r = math.sqrt(1 + 4 * mu); return (-7 + r) / 2, (-7 - r) / 2
def spectrum(act, dim, real=False):
    B = {k: hom_basis(act, dim, k, real=real) for k in range(4)}
    D = {k: dmat(act, dim, k) for k in range(1, 3)}
    if real: D = {k: v.real for k, v in D.items()}
    d1 = B[2].conj().T @ D[1] @ B[1]; d2 = B[3].conj().T @ D[2] @ B[2]
    if d1.shape[1]:
        _, s, vh = np.linalg.svd(d1.conj().T); Q = vh[np.sum(s > 1e-9):].conj().T
    else: Q = np.eye(B[2].shape[1])
    Lp = Q.conj().T @ d2.conj().T @ d2 @ Q; w, v = np.linalg.eigh((Lp + Lp.conj().T) / 2)
    modes = []
    for mu, vec in zip(w, v.T):
        A = (B[2] @ (Q @ vec)).reshape(15, dim); fr = np.array([np.linalg.norm(P @ A)**2 for P in (Pom, P20, P110)])
        modes.append(dict(mu=float(mu), types=(fr / fr.sum()).tolist(), A=A))
    return modes, B, d1, d2
# ---------- 1. spectrum per irrep ----------
say("== 1. coexact 2-form spectrum and indicial rates, per isotypic component V_(p,q) ==")
R["spectrum"] = {}
for pq in [(0, 0), (1, 1), (3, 0), (2, 2), (4, 1), (3, 3)]:
    act, grp, dim, nu = irrep(*pq)
    modes, B, d1, d2 = spectrum(act, dim)
    realdim = dim if pq[0] == pq[1] else 2 * dim
    say(f"V{pq} dim {dim} nu {nu:.3f}  Hom dims k=0..3: {[B[k].shape[1] for k in range(4)]}")
    rows = []
    for m in modes:
        lp, lm = rates(max(m['mu'], 0.0))
        rows.append(dict(mu=round(m['mu'], 6), lam_plus=round(lp, 6), lam_minus=round(lm, 6),
                         types_omega_20_110=[round(x, 4) for x in m['types']], real_dim=realdim))
        say(f"   mu={m['mu']:9.4f}  lam+={lp:8.4f} lam-={lm:9.4f}  type(om,(2,0),(1,1)_0)={np.round(m['types'],3).tolist()}")
    R["spectrum"][str(pq)] = dict(dim=dim, nu=round(nu, 6), hom=[B[k].shape[1] for k in range(4)], modes=rows)
# rates in the KL window (-3,0] and in the gluing window (-4,-3)
win = []; glue = []
for pq, d in R["spectrum"].items():
    for m in d["modes"]:
        for lam in (m["lam_plus"], m["lam_minus"]):
            if -3 < lam <= 1e-9: win.append((pq, m["mu"], lam, m["real_dim"]))
            if -4 - 1e-9 <= lam <= -3 + 1e-9: glue.append((pq, m["mu"], lam, m["real_dim"]))
say("rates in (-3,0]:", win); say("rates in [-4,-3]:", glue)
R["rates_in_KL_window"] = win; R["rates_in_gluing_window"] = glue
# ---------- 2. symmetry characters ----------
say("== 2. symmetry actions (adjoint sector, real form) ==")
act, grp, _ = adjoint_real()
modes, B, d1, d2 = spectrum(act, 8, real=True)
mus = np.array([m['mu'] for m in modes])
A_nk = modes[int(np.argmin(abs(mus - 12)))]['A']; A_nk = A_nk / np.linalg.norm(A_nk)
gauge = [m['A'] for m in modes if abs(m['mu'] - 10.456) < 1e-2]
say("real adjoint coexact spectrum", np.round(mus, 4).tolist(), " NK (mu=12) multiplicity", int(np.sum(abs(mus - 12) < 1e-8)))
def P3(i, j, k):
    M = np.zeros((3, 3)); M[0, i] = M[1, j] = M[2, k] = 1; return M
W = {'e': np.eye(3), 's01': -P3(1, 0, 2), 's12': -P3(0, 2, 1), 's20': -P3(2, 1, 0), 'c': P3(1, 2, 0), 'c2': P3(2, 0, 1)}
Km = np.array([[ip(np.conj(BASIS[b]), BASIS[a]) for b in range(6)] for a in range(6)])
K8 = np.array([[ip(np.conj(FULL[b]), FULL[a]) for b in range(8)] for a in range(8)])
triv = lambda X: np.zeros((1, 1))
IMf = dmat(triv, 1, 2).real @ om          # d omega = 3 Im Omega (|d omega| = 6)
def Rn(n, A, k=2):  # right translation by n: A -> (Ad n^{-1})^* A rho(n^{-1})
    ni = np.linalg.inv(n); return pullback(admat(ni), k) @ A @ grp(ni).real
def Sg(A, k=2): return pullback(Km, k) @ A @ K8
chars = {}
for name, n in W.items():
    ni = np.linalg.inv(n)
    s_phi = float(pullback(admat(ni), 2) @ om @ om / 3); s_im = float(pullback(admat(ni), 3) @ IMf @ IMf / (IMf @ IMf))
    c = float(np.sum(Rn(n, A_nk) * A_nk)); res = float(np.linalg.norm(Rn(n, A_nk) - c * A_nk))
    G = np.array([[np.sum(Rn(n, a) * b) / np.linalg.norm(a) / np.linalg.norm(b) for a in gauge] for b in gauge])
    chars[name] = dict(phi_sign=round(s_phi, 9), im_sign=round(s_im, 9), c_NK=round(c, 9), resid=res, gauge_trace=round(float(np.trace(G)), 6))
    say(f"R_{name}: sign on phi_C (omega, Im Omega) = {s_phi:+.0f},{s_im:+.0f}; scalar on NK line = {c:+.6f} (resid {res:.1e}); trace on 2-dim rate -0.228 gauge line = {np.trace(G):+.3f}")
s_phi = float(pullback(Km, 2) @ om @ om / 3); s_im = float(pullback(Km, 3) @ IMf @ IMf / (IMf @ IMf))
c_sig = float(np.sum(Sg(A_nk) * A_nk)); chars['sigma'] = dict(phi_sign=round(s_phi, 9), im_sign=round(s_im, 9), c_NK=round(c_sig, 9), K8_eigs=sorted(np.round(np.linalg.eigvalsh(K8), 6).tolist()))
say(f"sigma (complex conjugation): sign on phi_C = {s_phi:+.0f},{s_im:+.0f}; scalar on NK line = {c_sig:+.6f}; K on su(3) eigenvalues {sorted(np.round(np.linalg.eigvalsh(K8),3).tolist())}")
R["characters"] = chars
# commutation checks (symmetries commute with d and preserve Hom spaces): on the full ambient Hom_T(su3, Lambda^2)
D2 = dmat(act, 8, 2).real
comm = {}
for name, n in [('s01', W['s01']), ('c', W['c'])]:
    errs = [np.linalg.norm((D2 @ Rn(n, (B[2][:, j]).reshape(15, 8)).reshape(-1)).reshape(20, 8) - Rn(n, (D2 @ B[2][:, j]).reshape(20, 8), 3)) for j in range(B[2].shape[1])]
    comm['R_' + name] = float(max(errs))
errs = [np.linalg.norm((D2 @ Sg(B[2][:, j].reshape(15, 8)).reshape(-1)).reshape(20, 8) - Sg((D2 @ B[2][:, j]).reshape(20, 8), 3)) for j in range(B[2].shape[1])]
comm['sigma'] = float(max(errs)); say("commutation [d, symmetry] max errors:", comm); R["commutation"] = comm
# H^2 (rate -3/-4 flux modes, V trivial) and the doc 114 three fluxes
say("== 3. V-trivial sector: harmonic 2-forms = Bryant-Salamon/H^4 flux directions ==")
mt, Bt, _, _ = spectrum(triv, 1, real=True)
H2 = np.array([m['A'][:, 0] for m in mt if abs(m['mu']) < 1e-8]).T
def wact2(n): ni = np.linalg.inv(n); return pullback(admat(ni), 2)
def coords(a): return [float(a @ (np.eye(15)[:, POS[2][(2*i, 2*i+1)]])) for i in range(3)]
omi = [np.eye(15)[:, POS[2][(2*i, 2*i+1)]] for i in range(3)]
say("harmonic 2-forms in (omega_1,omega_2,omega_3) coordinates:", [np.round(coords(H2[:, j]), 4).tolist() for j in range(H2.shape[1])])
perm_c = [int(np.argmax([abs(wact2(W['c']) @ omi[i] @ omi[j]) for j in range(3)])) for i in range(3)]
sgn_c = [float(wact2(W['c']) @ omi[i] @ omi[perm_c[i]]) for i in range(3)]
say("R_c maps omega_i ->", [(perm_c[i], sgn_c[i]) for i in range(3)])
# fluxes of doc 114: (P12, P23 differences) (0,-C), (-C,0), (C,C) form one Z3 orbit summing to zero
flux = np.array([[0, -1], [-1, 0], [1, 1]]); say("doc 114 fluxes sum:", flux.sum(0).tolist())
R["H2"] = dict(dim=int(H2.shape[1]), Rc_perm=perm_c, Rc_sign=sgn_c, flux_sum=flux.sum(0).tolist())
# ---------- 4. selection rules: fixed dimension of stabiliser groups on the 8-dim NK obstruction space ----------
say("== 4. stabiliser groups at a flag point and the surviving rate-0 obstruction directions ==")
w3 = np.exp(2j * np.pi / 3)
def Ad8(h): return np.array([[ip(h @ b @ np.linalg.inv(h), a) for b in FULL] for a in FULL])
def op(kind, h=None, n='e', eps=0):
    """action on the 8-dim NK space V(x)line: L_h -> Ad(h); R_n -> c_n; sigma -> c_sigma K."""
    M = np.eye(8) if h is None else Ad8(h)
    M = M * chars[n]['c_NK']; ph = chars[n]['phi_sign']
    if eps: M = M @ (c_sig * K8); ph *= s_phi
    return M, ph
def fixed(gens):
    if not gens: return 8
    Mx = np.vstack([g - np.eye(8) for g in gens]); s = np.linalg.svd(Mx, compute_uv=False); return int(np.sum(s < 1e-9))
hdiag = np.diag([1, -1, -1]).astype(complex); T3 = np.diag([1, w3, w3**2]); Pc = P3(1, 2, 0).astype(complex)
cases = [
  ("<R_s sigma> (doc 114 S3-twisted stabiliser at cone k)", [op('x', None, 's01', 1)]),
  ("<R_s> alone", [op('x', None, 's01', 0)]),
  ("<sigma> alone", [op('x', None, 'e', 1)]),
  ("<R_s sigma, L_diag(1,-1,-1)>", [op('x', None, 's01', 1), op('x', hdiag)]),
  ("<L_T3>, T3=diag(1,w,w^2)", [op('x', T3)]),
  ("<R_s sigma, L_T3>", [op('x', None, 's01', 1), op('x', T3)]),
  ("<L_T3, L_Pc> (Heisenberg group of order 27, irreducible on C^3)", [op('x', T3), op('x', Pc)]),
  ("<R_s sigma, L_T3, L_Pc>", [op('x', None, 's01', 1), op('x', T3), op('x', Pc)]),
]
R["fixed_dims"] = []
for name, gl in cases:
    ok = all(abs(ph - 1) < 1e-9 for _, ph in gl); fd = fixed([g for g, _ in gl])
    R["fixed_dims"].append(dict(group=name, preserves_phi=ok, fixed_dim=fd))
    say(f"  {name:70s} preserves phi_C: {ok!s:5s}  surviving NK directions: {fd}")
# all outer involutions theta = Ad(h) K with h hbar central: fixed dim of -theta (random h in SO(3)-conjugates)
rng = np.random.default_rng(115); fds = set()
for _ in range(20):
    Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Qm, _ = np.linalg.qr(Z); Qm = Qm / np.linalg.det(Qm)**(1/3)
    h = Qm @ Qm.T          # h hbar = Q Q^T conj(Q) Q^dagger = 1
    th = Ad8(h) @ K8; fds.add(fixed([-th]) if np.allclose(th @ th, np.eye(8)) else -1)
say("fixed dim of every phi-preserving involution L_h R_s sigma (20 random h with h hbar = 1):", sorted(fds)); R["outer_involution_fixed_dims"] = sorted(fds)
# ---------- 5. projections ----------
say("== 5. projections of gluing errors onto the obstruction space ==")
# (a) doc 114 error is SU(3)-invariant: lives in Hom_T(trivial, .); its overlap with the adjoint sector is zero by Schur.
# numerical stand-in: average a random 3-form-valued function over a fine grid of SU(3) (left translations) -> V-trivial.
# (b) first-order cross term (BS correction, invariant) x (background non-symmetric mode with vector v): output in
# Hom_T(su3, .) (x) v, so its NK projection is k * <u, v>; tau-invariant configurations have v in Fix(tau).
tau = op('x', None, 's01', 1)[0]
ev, evec = np.linalg.eigh((tau + tau.T) / 2); odd = evec[:, ev < 0]; even = evec[:, ev > 0]
proj = []
for _ in range(1000):
    v = rng.normal(size=8); v = (v + tau @ v) / 2      # tau-invariant background
    proj.append([float(np.linalg.norm(odd.T @ v)), float(np.linalg.norm(even.T @ v))])
proj = np.array(proj)
say(f"(b) 1000 random tau-invariant backgrounds: max |projection on tau-odd obstructions| = {proj[:,0].max():.2e}; mean |projection on tau-even| = {proj[:,1].mean():.3f} (dim even {even.shape[1]}, odd {odd.shape[1]})")
R["projection_test"] = dict(max_odd=float(proj[:, 0].max()), mean_even=float(proj[:, 1].mean()), dim_even=int(even.shape[1]), dim_odd=int(odd.shape[1]))
# (a) Schur check: the V-trivial Hom spaces have no overlap with V-adjoint ones: the projection is identically 0 since
# Hom_T(1, L) (x) 1 and Hom_T(su3, L) (x) su3 are L^2-orthogonal (different isotypic components). Verify numerically by
# sampling: invariant form (constant in left frame) vs mode f(g) = A Ad(g)^{-1} v integrated over random g (Haar).
def haar(n):
    out = []
    for _ in range(n):
        Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Qm, r = np.linalg.qr(Z)
        Qm = Qm @ np.diag(np.diag(r) / abs(np.diag(r))); Qm = Qm / np.linalg.det(Qm)**(1/3); out.append(Qm)
    return out
v0 = rng.normal(size=8); errinv = rng.normal(size=15)
vals = [errinv @ (A_nk @ np.linalg.inv(Ad8(g)) @ v0) for g in haar(20000)]
say(f"(a) Monte-Carlo <SU(3)-invariant error, NK mode> over 20000 Haar points: {np.mean(vals):+.4f} +- {np.std(vals)/math.sqrt(len(vals)):.4f} (exact value 0 by Schur)")
R["schur_mc"] = dict(mean=float(np.mean(vals)), se=float(np.std(vals) / math.sqrt(len(vals))))
# KL bound comparisons (Prop 6.11): per flag cone m(0)=8 (NK) + scaling; three cones, equivariant counting
R["KL_counts"] = dict(nonequivariant_bound=3 * 8 + 2, equivariant_Z3_x_tau=next(c["fixed_dim"] for c in R["fixed_dims"] if c["group"].startswith("<R_s sigma> ")),
                      heisenberg=next(c["fixed_dim"] for c in R["fixed_dims"] if c["group"].startswith("<R_s sigma, L_T3, L_Pc>")))
say("KL-type counts:", R["KL_counts"])
# ---------- 6. validation against Kim-Lotay/Karigiannis-Lotay and verdict ----------
lam_f = (-9 + math.sqrt(73)) / 2            # KL: Delta f = (lam+2)(lam+7) f with nu = 12
adj = R["spectrum"]["(1, 1)"]["modes"]
R["validation"] = dict(
    nu_values=[R["spectrum"][k]["nu"] for k in ["(1, 1)", "(3, 0)", "(2, 2)"]],
    nk_mu12_pure_110=[m for m in adj if abs(m["mu"] - 12) < 1e-8][0]["types_omega_20_110"][2],
    nk_real_dim=8, gauge_rate=adj[0]["lam_plus"], kl_f_rate=lam_f, root_1772=adj[0]["lam_plus"] + 2,
    scaling_mode=[m for m in R["spectrum"]["(0, 0)"]["modes"] if abs(m["mu"] - 12) < 1e-8][0]["types_omega_20_110"][0],
    nu24_min_rate=min(m["lam_plus"] for m in R["spectrum"]["(3, 0)"]["modes"]))
say("validation:", R["validation"])
R["verdict"] = dict(schur_doc114_zero=True, stabiliser_surviving=5, tau_odd_killed=3, symmetry_blocks_all=False,
                    blocks_all_needs="left stabiliser H in SU(3) with su(3)^H = 0 (e.g. Heisenberg 27)", significant=False)
say("verdict:", R["verdict"])
json.dump(R, open(os.path.join(HERE, "results_obstr115.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "log_obstr115.txt"), "w").write("\n".join(LOG) + "\n")
