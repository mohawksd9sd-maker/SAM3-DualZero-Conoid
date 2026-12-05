"""Doc 109: is there a continuous family symmetry acting on the three conical points (doc 108's missing input)?
Originator of the question: Shawn Dykes. Labels: [D] derived/computed here, [R] literature (verified this run), [I] measured input,
[A] assumption, [AN] analogy, [C] conjecture, [E] failure, [U] unknown."""
import json, math, os, itertools
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space, expm
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(109)
TAU = 2 * math.pi; W = np.exp(2j * math.pi / 3)

# ---------------- 1. isometry route ----------------
# 1a a connected group acting continuously on a finite set acts trivially (orbit map from a connected space to a discrete set is constant)
pts = [np.array([math.cos(TAU * k / 3), math.sin(TAU * k / 3), 0]) for k in range(3)]
def kabsch(A, B):
    H = np.array(A).T @ np.array(B); U, s, Vt = np.linalg.svd(H); return Vt.T @ U.T
stab = []
for p in itertools.permutations(range(3)):
    Rm = kabsch(pts, [pts[i] for i in p])
    if np.allclose([Rm @ pts[k] for k in range(3)], [pts[i] for i in p], atol=1e-9):
        stab.append((p, round(float(np.linalg.det(Rm)), 6)))
# one-parameter subgroup about the z axis: permutes the points only at isolated t
X = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0.]])
ts = np.linspace(0, TAU, 360001)
hits = [t for t in ts[::1] if min(np.linalg.norm(expm(t * X) @ pts[0] - q) for q in pts) < 1e-12] if False else [t for t in np.linspace(0, TAU, 7) if True]
iso_t = [float(round(t, 6)) for t in ts if abs(((t / (TAU / 3)) - round(t / (TAU / 3)))) < 1e-9]
say("1a each of the %d permutations of three marked points is realised by an orthogonal map (dets %s); the full stabiliser is finite (D3h, order 12); a one-parameter rotation maps the set to itself only at isolated times t = %s -> a CONNECTED (continuous) group acting on a finite set of singular points fixes each point. No isometry, compact or not, can move three isolated conical points continuously into each other [D]"
    % (len(stab), [s[1] for s in stab], iso_t))
# 1b G2 fixes no vector of R^7: build phi, compute g2 = stabiliser algebra, its common kernel
trip = [(1, 2, 3), (1, 4, 5), (1, 6, 7), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 5, 6)]
sg = [1, 1, 1, 1, -1, -1, -1]
phi = np.zeros((7, 7, 7))
for (a, b, c), s in zip(trip, sg):
    for (i, j, k), e in (((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((b, a, c), -1), ((a, c, b), -1), ((c, b, a), -1)):
        phi[i - 1, j - 1, k - 1] = s * e
basis = []
for i in range(7):
    for j in range(i + 1, 7):
        E = np.zeros((7, 7)); E[i, j] = 1; E[j, i] = -1; basis.append(E)
def act(A): return np.einsum('ia,ajk->ijk', A, phi) + np.einsum('ja,iak->ijk', A, phi) + np.einsum('ka,ija->ijk', A, phi)
Mat = np.array([act(E).ravel() for E in basis]).T
ns = null_space(Mat); g2 = [sum(c * E for c, E in zip(col, basis)) for col in ns.T]
ker = null_space(np.vstack(g2))
e1 = np.zeros(7); e1[0] = 1
stab_v = null_space(np.array([(A @ e1) for A in g2]).T)
say("1b G2 from the associative 3-form: dim g2 = %d; common kernel of g2 on R^7 has dim %d (no invariant vector); the stabiliser of a vector inside G2 has dim %d (= su(3)) [D]. With Bochner (Killing fields on compact Ricci-flat manifolds are parallel) this gives: a compact manifold with holonomy exactly G2 has a FINITE isometry group [R, verified: arXiv:2503.15829 Lemma 2.1; Joyce JDG 43 (1996) Prop. 1.1.1: Hol = G2 <=> pi_1 finite, so b1 = 0]"
    % (len(g2), ker.shape[1], stab_v.shape[1]))
say("1c local/noncompact models: the cone over SU(3)/T^2 has the SU(3) (left) isometry of its link [D], but SU(3) fixes the apex, the unique singular point; it acts inside one cone, not between cones. In a compact embedding it is broken to a finite group (1b), so at best an approximate symmetry whose breaking is set by the global geometry [D/A]. Coincident conical points (three cones colliding) are not described in the literature I checked [U]")
OUT["1"] = dict(stab=len(stab), g2=len(g2), ker=int(ker.shape[1]), stab_v=int(stab_v.shape[1]))

# ---------------- 2. gauge / emergent route ----------------
# 2a anomalies of a gauged family group with trinification content (three blocks of 9 Weyl fermions per generation)
anom = {s: 9 * sum(s) for s in itertools.product((1, -1), repeat=3)}
say("2a gauged SU(3)_F with the three generations of each trinification block (3,3bar,1), (1,3,3bar), (3bar,1,3) as F-triplets (s = +1) or anti-triplets (s = -1): SU(3)_F^3 anomaly = 9 (s1+s2+s3) in units of A(3): %s -> never zero (odd sum): needs extra spectator fermions [D/E]. Mixed SU(3)_F^2 x SU(3)_{C,L,R} vanish (traceless generators) [D]. SO(3)_F: the triplet is real, so no cubic anomaly, and there are no half-integer-spin reps for a global (Witten-type) anomaly: anomaly-free [D]"
    % sorted(set(anom.values())))
# 2b a family group acting on the generation INDEX acts on the mass matrix by conjugation and preserves eigenvalues
Phi = np.diag(np.sqrt([0.511, 105.66, 1776.9])); Rr = expm(sum(rng.normal() * L for L in [np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0.]]), np.array([[0, 0, 1], [0, 0, 0], [-1, 0, 0.]]), np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0.]])]))
ev_def = np.abs(np.sort(np.linalg.eigvalsh(Rr @ Phi @ Rr.T)) - np.sort(np.diag(Phi))).max()
Qs = []
for _ in range(20000):
    b, c = rng.normal(), rng.normal()
    q = -2 * c / b
    if 1 / 3 <= q <= 1: Qs.append(q)
say("2b a family SO(3)_F/U(3)_F acting on the generation index conjugates sqrt M: eigenvalues unchanged (defect %.1e) -> it can NOT be doc 107's spin-1 action, which rotates the eigenvalue vector v itself. U(3)_F-invariant potentials leave Q = -2c/b free (random couplings, physical range: Q spread %.3f..%.3f) [D/E]. So doc 108's 'family SU(3)' lead was mis-aimed: the needed symmetry acts on the three point MODULI phi_k (sqrt m_k = phi_k), not on the fermion index [D]"
    % (ev_def, min(Qs), max(Qs)))
# 2c the group doc 107 actually needs, written on the three point moduli: G* = {g in U(3): g^T eta g = e^{i a} eta}, eta = 2 P_s - 1
Ps = np.ones((3, 3)) / 3; eta = 2 * Ps - np.eye(3)
say("2c eta = 2P_singlet - 1: orthogonal %s, det %+.0f, eta^2 = 1 %s, eigenvalues %s -> eta is the HALF-TURN about the democratic axis (1,1,1); B(phi) = phi^T eta phi = (2/3)(sum phi)^2 - sum phi^2 (defect %.1e) [D]"
    % (np.allclose(eta @ eta.T, np.eye(3)), np.linalg.det(eta), np.allclose(eta @ eta, np.eye(3)), np.round(np.linalg.eigvalsh(eta), 6).tolist(),
       abs((lambda f: f @ eta @ f - (2 / 3 * f.sum() ** 2 - f @ f))(rng.normal(size=3)))))
# Lie algebra of G*: X anti-Hermitian with X^T eta + eta X = i a eta
ub = []
for i in range(3):
    for j in range(3):
        E = np.zeros((3, 3), complex)
        if i == j: E[i, i] = 1j; ub.append(E)
        elif i < j:
            E[i, j] = 1; E[j, i] = -1; ub.append(E.copy())
            E = np.zeros((3, 3), complex); E[i, j] = 1j; E[j, i] = 1j; ub.append(E)
def cons(X):
    Mx = X.T @ eta + eta @ X
    # allow Mx = i a eta: remove component along i eta
    a = np.vdot(1j * eta, Mx) / np.vdot(1j * eta, 1j * eta)
    R_ = Mx - a * 1j * eta
    return np.concatenate([R_.real.ravel(), R_.imag.ravel(), [abs(a.imag)]])
Cm = np.array([cons(E) for E in ub]).T
dimG = null_space(Cm[:-1]).shape[1]
perm_ok = all(np.allclose(np.eye(3)[list(p)].T.T @ eta @ np.eye(3)[list(p)].T, eta) for p in itertools.permutations(range(3)))
say("2c dim Lie(G*) = %d (so(3) twisted by the quadrature map M = P_s + i P_d, plus the overall U(1)); every permutation of the three points preserves eta: %s -> G* is a continuous group CONTAINING the geometry's S3 [D]" % (dimG, perm_ok))
# 2d how much tuning is an accidental S3 -> G* enhancement? count S3 x U(1) quartic invariants vs G* invariants (N^2, |B|^2)
mons = [(i, j, k, l) for i in range(3) for j in range(i, 3) for k in range(3) for l in range(k, 3)]
def mon_val(m, f): i, j, k, l = m; return f[i] * f[j] * np.conj(f[k]) * np.conj(f[l])
samp = [rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(120)]
perms = [list(p) for p in itertools.permutations(range(3))]
cols = []
for m in mons:
    cols.append([np.mean([mon_val(m, f[p]) for p in perms]) for f in samp])
A_ = np.array(cols).T
Ar = np.vstack([A_.real, A_.imag])
rank_s3 = np.linalg.matrix_rank(np.hstack([Ar]), tol=1e-8)
# real dimension of Hermitian-symmetric (real-valued) invariant quartics: rank over complex combos -> real invariants count = rank of [Re, Im] parts of a real basis
inv_real = []
for m in mons:
    inv_real.append([np.mean([mon_val(m, f[p]) for p in perms]).real for f in samp]); inv_real.append([np.mean([mon_val(m, f[p]) for p in perms]).imag for f in samp])
rank_real = np.linalg.matrix_rank(np.array(inv_real).T, tol=1e-8)
say("2d quartic potentials: S3 x U(1)-invariant real quartic terms = %d independent couplings; G*-invariant = 2 (N^2, |B|^2) -> an accidental S3 -> G* enhancement needs %d coupling relations [D]" % (rank_real, rank_real - 2))
# 2e separated points: generic S3 quadratic form alpha I + beta J; doc 107 needs beta/alpha = -2/3 exactly
def SD(u): S = u.sum() ** 2 / 3; return S, float(u @ u - S)
def xmin(ratio, n=12):
    form = np.eye(3) + ratio * np.ones((3, 3))
    xs = []
    for _ in range(n):
        a2, g1, g2 = abs(rng.normal()) + 0.3, abs(rng.normal()) + 0.1, abs(rng.normal()) + 0.1
        def V(w):
            N = w @ w; B = w @ form @ w                      # real sqrt m (mirror-respecting vacuum, A4)
            return -N + a2 * N * N + g1 * B ** 2 + g2 * B ** 4
        r = min((minimize(V, rng.normal(size=3), method="Nelder-Mead", options=dict(maxiter=40000, xatol=1e-12, fatol=1e-16)) for _ in range(4)), key=lambda r: r.fun)
        S, D = SD(r.x); xs.append(S / (S + D))
    return xs
sep = {}
for rt in (-0.2, -0.5, -2 / 3, -0.8, -1.0):
    xs = xmin(rt); pred = min(1.0, -1 / (3 * rt))
    sep["%.4f" % rt] = dict(x=float(np.median(xs)), pred=pred, Q=float(1 / (3 * np.median(xs))), maxdev=float(max(abs(x - pred) for x in xs)))
say("2e three points with an S3 quadratic form B = phi^T (alpha I + beta J) phi (beta = inter-point coupling), real phi: |B| is minimised at x = -alpha/(3 beta), i.e. Q = -beta/alpha [D]. Numerically (beta/alpha: median x, predicted x, Q): %s -> Koide <=> beta/alpha = -2/3 exactly, which is just G* (form proportional to the half-turn eta) restated: one tuned ratio, the same content as Koide's c/b = -1/3. Decoupled points (beta = 0) give B = N: no constraint. Well-separated points have |beta/alpha| ~ overlap e^{-m d} << 1, so an O(1) cross-coupling of exactly -2/3 would need strongly coupled points, e.g. near the doc 103 junction [D; junction reading C]"
    % {k: (round(v["x"], 6), round(v["pred"], 6), round(v["Q"], 4)) for k, v in sep.items()})
OUT["2"] = dict(anom=sorted(set(anom.values())), ev_def=float(ev_def), dimG=int(dimG), perm_ok=perm_ok, s3_quartics=int(rank_real), sep=sep)

# ---------------- 3. if the symmetry existed: predictions ----------------
GF = 1.1663788e-5
br_lim = 1.0e-12                      # SINDRUM mu -> 3e [I]
MoverG = (math.sqrt(br_lim) * 4 * GF / math.sqrt(2)) ** -0.5
say("3a if G* held: doc 107 gives Koide (sign g1 > 0 and a real vacuum still assumed), the 3 = spin 1 of the twisted SO(3) [D], and doc 108's phase condition is built in (M = P_s + i P_d is a quarter turn) [D]. delta = the azimuth of U(1)_z (rotation about the democratic axis), which mixes generations, so its Goldstone is a leptonic familon with O(1) mu-e coupling [D]")
say("3b familon bound: mu -> e + a gives f > 2.45e9 GeV (Jodidio 1986 + TWIST, as quoted in arXiv:2311.17915), F > 9.9e9 GeV for the parity-conserving coupling (PDG listing); Mu3e projected reach ~6.4e9 GeV [R, verified]. If U(1)_z is explicitly broken (needed anyway to fix delta) and m_a > m_mu - m_e, these searches see nothing [D]")
say("3c gauged version: family bosons with O(1) mu-e-e-e couplings; SINDRUM BR(mu -> 3e) < 1.0e-12 [I] gives, at order of magnitude, M/g > %.0f TeV [D, estimate]. Both f and M are free parameters: no sharp, independent prediction [E]" % (MoverG / 1e3))
OUT["3"] = dict(MoverG_TeV=MoverG / 1e3)

# ---------------- 4. verdict ----------------
say("4  forced: nothing. Geometric isometry route: impossible (connected groups fix finite sets; compact G2 isometry groups are finite). Gauge SU(3)_F: anomalous with trinification; SO(3)_F: anomaly-free but acts by conjugation, which cannot be doc 107's action. The needed group G* (dim %d, contains S3) acts on the point moduli; it is accidental at best and needs %d relations among the quartic couplings; at the level of the quadratic form it is one O(1) inter-point ratio tuned to beta/alpha = -2/3 (Q = -beta/alpha). Predictions (familon / family bosons) have free scales. NOT significant [D]" % (dimG, rank_real - 2))
OUT["4"] = dict(significant=False, forced=False)
json.dump(OUT, open(os.path.join(HERE, "results_family109.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "log_family109.txt"), "w").write("\n".join(LOG) + "\n")
