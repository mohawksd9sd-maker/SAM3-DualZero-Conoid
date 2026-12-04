"""Doc 103: G2 cones with point-like singularities - CP^3 and SU(3)/T^2 (question: Shawn Dykes).
1 topology -> C-field symmetries (K = H^2(Y;U(1)), unbroken = H^2(M;U(1))) and number of classical limits; S^3xS^3 for comparison
2 SU(3)/T^2: Weyl S3 on the weights w_i (w1+w2+w3=0), mirror tau_i; moduli space from W = l Phi1 Phi2 Phi3: three branches meeting at a junction
3 Z_n quotients -> brane quivers (CP^3: 2 stacks, SU(3)/T^2: 3 stacks); local anomaly test; minimal chiral anomaly-free ring
4 n = 3: SU(3)^3 trinification charges, Higgs doublets inside the L-R bridge field, which field the mirror fixes; branch masses and unbroken groups
5 'no true zero' + S3 orbit counting -> conical points in multiples of 3; one-loop finiteness b = 9 - 3 n_g -> n_g = 3
6 forced numbers vs PDG 2024: sin^2 theta_W = 3/8 at unification; one-loop MSSM running -> sin^2(M_Z), alpha_s(M_Z)"""
import json, math, os, itertools
import numpy as np
import sympy as sp
from scipy.linalg import null_space
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(103)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------- 1 topology
t = sp.symbols("t")
poin = {"CP3": 1 + t**2 + t**4 + t**6, "SU3/T2": sp.expand((1 + t**2) * (1 + t**2 + t**4)), "S3xS3": sp.expand((1 + t**3) ** 2),
        "S4": 1 + t**4, "CP2": 1 + t**2 + t**4, "S3": 1 + t**3}
betti = {k: [int(sp.Poly(v, t).coeff_monomial(t**i)) for i in range(7)] for k, v in poin.items()}
cones = {"CP3": ("S4", 1), "SU3/T2": ("CP2", 3), "S3xS3": ("S3", 3)}     # (core M, number of classical X's)
top = {}
for Y, (Mc, nX) in cones.items():
    top[Y] = dict(b2Y=betti[Y][2], b2M=betti[Mc][2], euler=sum((-1) ** i * b for i, b in enumerate(betti[Y])), classical_limits=nX)
    say("1  cone on %s: Betti %s, chi = %d; core %s (b2 = %d): C-field symmetry K = U(1)^%d broken to U(1)^%d; classical limits: %d" % (Y, betti[Y], top[Y]["euler"], Mc, betti[Mc][2], betti[Y][2], betti[Mc][2], nX))
say("1  the number of classical limits = |Weyl/automorphism orbit of the fibration choice|: CP^3 = Sp(2)/(SU2xU1) has only a Z2 centraliser (acting trivially on S^4) -> 1; SU(3)/T^2: Weyl S3 permutes 3 complex structures -> 3 [R: AW sec 2.2-2.3]")
OUT["1"] = top

# ---------- 2 SU(3)/T^2: weights, mirrors, branches
a1 = np.array([1.0, 0]); a2 = np.array([-0.5, math.sqrt(3) / 2])
fw1 = (2 * a1 + a2) / 3                                   # fundamental weight
R120 = np.array([[math.cos(2 * math.pi / 3), -math.sin(2 * math.pi / 3)], [math.sin(2 * math.pi / 3), math.cos(2 * math.pi / 3)]])
w = [fw1, R120 @ fw1, R120 @ R120 @ fw1]
sumw = np.linalg.norm(sum(w))
def refl(v, n): n = n / np.linalg.norm(n); return v - 2 * (v @ n) * n
taus = {i: (lambda v, i=i: refl(v, w[i])) for i in range(3)}
tau_ok = all(np.allclose(taus[i](w[i]), -w[i]) and np.allclose(taus[i](w[(i + 1) % 3]), -w[(i + 2) % 3]) for i in range(3))
say("2  weights w_i (unbroken U(1) on branch i) rotated by 120 deg: |w1+w2+w3| = %.1e; mirror tau_i (reflection) sends w_i -> -w_i and w_(i+1) -> -w_(i+2): %s" % (sumw, tau_ok))
P1, P2, P3, lam = sp.symbols("Phi1 Phi2 Phi3 lambda", complex=True)
W = lam * P1 * P2 * P3
crit = sp.solve([sp.diff(W, v) for v in (P1, P2, P3)], [P1, P2, P3], dict=True)
crit_s = [str(c) for c in crit]
v = sp.symbols("v", positive=True)
H = sp.hessian(W, (P1, P2, P3)).subs({P1: v, P2: 0, P3: 0})
masses = sorted(set(abs(x) for x in H.eigenvals().keys()), key=str)
say("2  W = lambda Phi1 Phi2 Phi3: critical set %s -> THREE branches (lines) meeting at the junction Phi = 0; on branch 1 the Hessian eigenvalues are %s: Phi2, Phi3 pair up with mass |lambda v| (a Yukawa-type mass from the vev of Phi1)" % (crit_s, [str(m) for m in masses]))
say("2  the junction (origin) is the only S3-fixed point: all three U(1)s restored, extra massless fields, a phase transition (not the smooth CP^1 of S^3xS^3) [D/R]; tau_i fixes branch i")
OUT["2"] = dict(sumw=sumw, tau_ok=tau_ok, branches=len(crit), masses=[str(m) for m in masses])

# ---------- 3 quivers and anomalies
def ring_anomaly(k, n, chiral=True):
    # k stacks U(n) on a ring; bifundamental (n_a, nbar_{a+1}) for each a
    A = np.zeros(k)
    for a in range(k):
        b = (a + 1) % k
        if a == b: continue
        A[a] += n; A[b] -= n
    return A
quiv = {"CP3 (2 stacks, one (n,nbar))": [3, -3], "SU3/T2 (3 stacks, ring)": ring_anomaly(3, 3).tolist()}
rings = {k: ring_anomaly(k, 3).tolist() for k in (3, 4, 5)}
say("3  SU(n)^3 cubic anomalies (n=3): CP^3 quiver %s (anomalous; fine only because the stacks are non-compact global symmetries), SU(3)/T^2 ring %s (anomaly-free at one point) [D]" % (quiv["CP3 (2 stacks, one (n,nbar))"], quiv["SU3/T2 (3 stacks, ring)"]))
say("3  a single bifundamental between 2 stacks is anomalous, a pair is vector-like; ring quivers with k >= 3 are chiral and anomaly-free (%s) -> 3 stacks is the MINIMAL chiral anomaly-free configuration [D]; this 3 counts stacks (colour, L, R), not generations" % rings)
OUT["3"] = dict(cp3=[3, -3], ring3=rings[3])

# ---------- 4 trinification at n = 3
qL = np.array([2 / 3, -1 / 3, -1 / 3])     # Q contribution of a 3 of SU(3)_L or SU(3)_R: T3 + T8/sqrt3
states = []
for c in range(3):
    for i in range(3): states.append(("quark (3_c,3_L,1)", qL[i], [0.5, -0.5, 0][i], 0.0))
for c in range(3):
    for j in range(3): states.append(("antiquark (3bar_c,1,3bar_R)", -qL[j], 0.0, [-0.5, 0.5, 0][j]))
lepton = {}
for i in range(3):
    for j in range(3):
        q = qL[j] - qL[i]; states.append(("lepton/Higgs (1,3bar_L,3_R)", q, [-0.5, 0.5, 0][i], [0.5, -0.5, 0][j])); lepton[(i, j)] = q
Q = np.array([s[1] for s in states]); T3L = np.array([s[2] for s in states])
trQ, trQ3 = Q.sum(), (Q ** 3).sum()
s2 = (T3L ** 2).sum() / (Q ** 2).sum()
doublets = []
for j in range(3):
    pair = (lepton[(0, j)], lepton[(1, j)]); Y = pair[0] - (-0.5)
    doublets.append(dict(R_index=j, charges=[round(float(x), 4) for x in pair], Y=round(float(np.mean(pair)), 4)))
say("4  SU(3)^3 one generation = 27 states: Tr Q = %.1e, Tr Q^3 = %.1e; sin^2 theta_W = Tr T3L^2 / Tr Q^2 = %.4f (= 3/8) at the unification point [D]" % (trQ, trQ3, s2))
say("4  SU(2)_L doublets inside the L-R bridge field (1,3bar_L,3_R): %s -> Y = +1/2 (H_u-like) and Y = -1/2 (twice: lepton doublet and H_d-like): the Higgs quantum numbers live exactly in the field stretched between the L and R stacks [D]" % doublets)
say("4  mirror tau_i fixes Phi_i, which joins stacks D_(i-1), D_(i+1) and swaps them: with D_i = colour, the fixed field is the L-R bridge (lepton/Higgs), while quarks <-> antiquarks are swapped [D given R: AW sec 2.3, 3.1]")
# branch masses / unbroken groups for a vev of the L-R bridge V (3x3)
def unbroken_dim(V):
    # real dimension of {(A_L, A_R) in u(n) x u(n): A_L V - V A_R = 0}
    n = V.shape[0]; ub = []
    for a in range(n):
        E = np.zeros((n, n), complex); E[a, a] = 1j; ub.append(E)
        for b in range(a + 1, n):
            E = np.zeros((n, n), complex); E[a, b], E[b, a] = 1, -1; ub.append(E)
            E = np.zeros((n, n), complex); E[a, b], E[b, a] = 1j, 1j; ub.append(E)
    cols = [(E @ V).ravel() for E in ub] + [(-V @ E).ravel() for E in ub]
    M = np.array(cols).T; M = np.vstack([M.real, M.imag])
    return 2 * n * n - np.linalg.matrix_rank(M, tol=1e-9)
def massive_pairs(V):
    n = V.shape[0]
    Mm = np.zeros((n * n, n * n), complex)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    Mm[a * n + b, c * n + d] = V[d, a] * (b == c)     # d^2/dPhi2_ab dPhi3_cd Tr(V Phi2 Phi3)
    return np.linalg.matrix_rank(Mm)
vevs = {"V = v 1 (full)": np.eye(3), "V = diag(0,0,v) (rank 1)": np.diag([0, 0, 1.0]), "V = diag(0,v,v) (rank 2)": np.diag([0, 1.0, 1.0])}
br = {k: dict(unbroken_dim=int(unbroken_dim(V)), massive_pairs=int(massive_pairs(V)), massless_pairs=9 - int(massive_pairs(V))) for k, V in vevs.items()}
say("4  vev of the L-R bridge (U(3)_L x U(3)_R, dim 18): %s ; full vev -> diagonal U(3) (dim 9), all 9 quark-antiquark pairs massive (vector-like, chirality lost); rank-1 vev -> U(2)_L x U(2)_R x U(1) (dim 9, a left-right symmetric model) with 6 pairs massless [D]" % br)
OUT["4"] = dict(trQ=trQ, trQ3=trQ3, s2=s2, doublets=doublets, branches=br)

# ---------- 5 orbit counting and finiteness
S3 = list(itertools.permutations(range(3)))
subgroups = {"S3": S3, "Z3": [(0, 1, 2), (1, 2, 0), (2, 0, 1)], "Z2(tau_1)": [(0, 1, 2), (0, 2, 1)], "1": [(0, 1, 2)]}
def fixes_a_branch(G): return any(all(g[i] == i for g in G) for i in range(3))
allowed = {k: dict(fixes_branch=fixes_a_branch(G) or k == "1", orbit=6 // len(G)) for k, G in subgroups.items()}
orbit_sizes = sorted(set(v["orbit"] for k, v in allowed.items() if v["fixes_branch"]))
say("5  'no true zero' forbids the junction, so every conical point sits on a branch; a point's stabiliser must fix its branch: %s -> allowed orbit sizes %s -> number of S3-related conical points = 3k, minimum 3 [D given A: compact G2 with global S3 inducing the local Weyl S3]" % (allowed, orbit_sizes))
b_one_loop = {ng: 9 - 3 * ng for ng in range(1, 6)}
say("5  N=1 SU(3)^3 one-loop coefficient b = 3 C2 - sum T(R) = 9 - 3 n_g: %s -> asymptotically free for n_g <= 2, Landau pole for n_g >= 4, exactly scale-free (finite at one loop) only for n_g = 3 [D; R: Ma-Mondragon-Zoupanos finite SU(3)^3]" % b_one_loop)
OUT["5"] = dict(orbit_sizes=orbit_sizes, b=b_one_loop)

# ---------- 6 forced numbers vs data (one-loop MSSM below unification, SUSY threshold at M_Z) [A]
aem, s2z, als, dals = 1 / 127.951, 0.23122, 0.1180, 0.0009
a1 = 5 / 3 * aem / (1 - s2z); a2 = aem / s2z
b1, b2, b3 = 33 / 5, 1.0, -3.0
L = (1 / a1 - 1 / a2) / ((b1 - b2) / (2 * math.pi)); MU = 91.1876 * math.exp(L)
aU = 1 / (1 / a1 - b1 / (2 * math.pi) * L)
a3_pred = 1 / (1 / aU + b3 / (2 * math.pi) * L)
s2_pred = 0.2 + 7 / 15 * aem / als
say("6  one-loop MSSM from sin^2 = 3/8 at M_U: M_U = %.2e GeV, alpha_U^-1 = %.1f, predicted alpha_s(M_Z) = %.4f vs PDG 0.1180 +- 0.0009 ; predicted sin^2(M_Z) from alpha_s = %.4f vs 0.23122 +- 0.00004 [D]; two-loop and thresholds shift these by ~1-3%% [R] -> consistent at the ~1%% level, the standard SUSY-unification success, not specific to G2" % (MU, 1 / aU, a3_pred, s2_pred))
OUT["6"] = dict(MU=MU, aU_inv=1 / aU, as_pred=a3_pred, s2_pred=s2_pred)
json.dump(OUT, open(os.path.join(HERE, "results_cones103.json"), "w"), indent=1, default=lambda o: str(o))
open(os.path.join(HERE, "log_cones103.txt"), "w").write("\n".join(LOG) + "\n")
