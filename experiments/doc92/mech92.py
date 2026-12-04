"""Doc 92 part A: can the f2 Lambda^2 contribution to scalar soft masses cancel while Newton's constant stays right?
Every number below is computed here.  Sections:
 A  cutoff-moment structure (M1): gravity and the scalar-mass term are the SAME heat-kernel coefficient a2, times f2.
    Verified on the round S^4 with exact spectra for 5 cutoff functions (incl. signed ones).
 B  fermionic SUSY spectral triple (M2): the Lambda^2 scalar term is -f2 Lambda^2 tr_F(Phi^2): negative definite.
 C  per-spin heat-kernel data from explicit gamma matrices / SU(N) generators: a2 (gravity units) and a4 (F^2 units).
    Scalar and Dirac a2 also checked against exact S^4 spectra.
 D  supertrace (graded) bosonic action (M3): Str M^2(phi) field-independence checked numerically on a toy model with a U(1),
    and its failure when Tr Q != 0.  Gravity survives with coefficient (N_chi - N_V).  F^2 coefficients = one-loop b_i.
 E  split-cutoff graded action (M4): explicit f_B with f_B(0) = 0 and matching moments.
 F  Dual-Zero ladder as a Pauli-Villars sum (M5).
Framework / questions: Shawn Dykes."""
import json, math, os
import numpy as np
from scipy.integrate import quad
from scipy.special import comb
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- A  moments
# Tr f(P/L^2) ~ (1/16pi^2) Int [ f4 L^4 tr1 + f2 L^2 tr(E + R/6) + f0 a4 ],  f4 = Int u f, f2 = Int f, f0 = f(0)
CUT = {"exp": lambda u: np.exp(-u), "gauss": lambda u: np.exp(-u * u),
       "bump": lambda u: np.where(u < 1, (1 - u) ** 3, 0.0),
       "signed_exp": lambda u: (1 - 1.5 * u + 0.4 * u * u) * np.exp(-u),       # f takes both signs
       "flat_step": lambda u: 1 / (1 + np.exp(np.minimum(8 * (u - 1), 700)))}
def mom(f):
    return dict(f0=float(f(np.array(0.0))), f2=quad(lambda u: float(f(np.array(u))), 0, 60, limit=400)[0],
                f4=quad(lambda u: u * float(f(np.array(u))), 0, 60, limit=400)[0])
# exact spectrum of the scalar Laplacian on the unit S^4: l(l+3), degeneracy (2l+3)(l+1)(l+2)/6; Vol = 8pi^2/3, R = 12
l = np.arange(0, 6000, dtype=float); lam_s = l * (l + 3); deg_s = (2 * l + 3) * (l + 1) * (l + 2) / 6
V4, R4 = 8 * math.pi ** 2 / 3, 12.0
def trace(f, L, m2=0.0):
    return float(np.sum(deg_s * f((lam_s + m2) / L ** 2)))
L = 60.0
resA = {}
for n, f in CUT.items():
    M = mom(f)
    pre = V4 / (16 * math.pi ** 2)
    curv = (trace(f, L) - pre * M["f4"] * L ** 4) / (pre * M["f2"] * L ** 2)          # -> R/6 = 2
    h = 1.0
    mass = (trace(f, L, h) - trace(f, L, -h)) / (2 * h) / (pre * M["f2"] * L ** 2)      # -> -1  (E = -m^2)
    resA[n] = dict(**M, curvature_coeff=curv, mass_coeff=mass, ratio=mass / curv)
    say("A", n, "f0=%.4f f2=%.4f f4=%.4f  a2 curvature/(f2) = %.4f (R/6=2)  mass/(f2) = %.4f (-1)" % (M["f0"], M["f2"], M["f4"], curv, mass))
OUT["A_moments_S4"] = resA
# CCM: 1/(2 kappa^2) = (96 f2 L^2 - f0 c)/(24 pi^2), c = Tr(MM^+) >= 0: f2 <= 0 => 1/kappa^2 <= 0
OUT["A_nogo"] = "gravity and scalar Lambda^2 terms are both f2 * a2; ratio independent of f (all 5 cutoffs); f2 = 0 => 1/G <= 0 (c >= 0)"

# ---------------------------------------------------------------- B  fermionic triple: sign of the Lambda^2 scalar term
rng = np.random.default_rng(92)
mins = []
for _ in range(2000):
    n = 6; A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); Phi = np.block([[np.zeros((n, n)), A], [A.conj().T, np.zeros((n, n))]])
    mins.append(np.trace(Phi @ Phi).real / np.sum(abs(A) ** 2))
OUT["B_trPhi2_over_norm"] = [min(mins), max(mins)]
say("B tr_F(Phi^2)/|A|^2 in [%.3f, %.3f]: the f2 term -f2 L^2 tr Phi^2 is negative definite -> no internal cancellation" % (min(mins), max(mins)))

# ---------------------------------------------------------------- C  per-spin heat-kernel coefficients
_s1, _s2, _s3, _1 = (np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex), np.eye(2))
g = [np.kron(_s1, _s1), np.kron(_s1, _s2), np.kron(_s1, _s3), np.kron(_s2, _1)]       # Euclidean gamma matrices
assert all(np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4)) for a in range(4) for b in range(4))
# su(2) anti-hermitian generators in the fundamental (T = 1/2) and adjoint (C = 2)
s = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
Tf = [-0.5j * x for x in s]
Ta = [np.array([[-(np.array([[0, 0, 0], [0, 0, 1], [0, -1, 0]]), np.array([[0, 0, -1], [0, 0, 0], [1, 0, 0]]),
                  np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]]))[k][i][j] for j in range(3)] for i in range(3)]) for k in range(3)]
Fa = rng.normal(size=(3, 4, 4)); Fa = Fa - Fa.transpose(0, 2, 1)       # F^a_{mu nu}, Euclidean, antisymmetric
F2 = float(np.sum(Fa ** 2))                                             # F^a_{mu nu} F^a_{mu nu}
def Fmat(T):
    return [[sum(Fa[a, m, n] * T[a] for a in range(3)) for n in range(4)] for m in range(4)]
def a4_scalar(T):          # one complex scalar: tr (1/12) Omega^2
    F = Fmat(T); return sum(np.trace(F[m][n] @ F[m][n]) for m in range(4) for n in range(4)).real / 12
def a4_dirac(T):           # D^2 = -nabla^2 + (1/2) gamma^mu gamma^nu F_mu nu  => E = -(1/2) g g F ; tr[(1/12)Omega^2 + (1/2)E^2]
    F = Fmat(T); d = T[0].shape[0]
    Om2 = sum(np.trace(np.kron(np.eye(4), F[m][n] @ F[m][n])) for m in range(4) for n in range(4))
    E = -0.5 * sum(np.kron(g[m] @ g[n], F[m][n]) for m in range(4) for n in range(4))
    return (Om2 / 12 + 0.5 * np.trace(E @ E)).real
def a4_vector(T):          # background Feynman gauge: (-D^2 delta_mu nu - 2 F_mu nu) on A_mu  (vector index x adjoint)
    F = Fmat(T); d = T[0].shape[0]
    Om2 = sum(np.trace(np.kron(np.eye(4), F[m][n] @ F[m][n])) for m in range(4) for n in range(4))
    E = np.zeros((4 * d, 4 * d), dtype=complex)
    for m in range(4):
        for n in range(4):
            E[m * d:(m + 1) * d, n * d:(n + 1) * d] = 2 * F[m][n]
    return (Om2 / 12 + 0.5 * np.trace(E @ E)).real
# one-loop weights in Gamma: complex scalar +1, Weyl -1/4 (of Dirac D^2), vector +1/2, complex ghost -1 ; b = -4 sum w a4 / (T F^2)
bS = -4 * a4_scalar(Tf) / (0.5 * F2); bW = -4 * (-0.25) * a4_dirac(Tf) / (0.5 * F2)
bV = -4 * (0.5 * a4_vector(Ta) - 1 * a4_scalar(Ta)) / (2 * F2)
say("C F^2 units (beta-function normalisation): complex scalar %.4f (1/3), Weyl %.4f (2/3), vector+ghosts %.4f (-11/3)" % (bS, bW, bV))
OUT["C_b_per_spin"] = dict(complex_scalar=bS, weyl=bW, vector=bV)
# gravity a2 units: tr(E + R/6), with E = 0 (scalar), -R/4 (spinor, Lichnerowicz), -Ric (1-form, Weitzenbock [R])
Rv = 1.0
a2 = dict(real_scalar=Rv / 6, dirac=4 * (Rv / 6 - Rv / 4), vector=-Rv + 4 * Rv / 6, ghost=Rv / 6)
gw = dict(real_scalar=0.5 * a2["real_scalar"], weyl=-0.25 * a2["dirac"], vector=0.5 * a2["vector"] - 1 * a2["ghost"])
unit = gw["real_scalar"]
G_units = {k: v / unit for k, v in gw.items()}
say("C gravity units (real scalar = 1): Weyl %.3f, vector+ghosts %.3f ; chiral multiplet %.1f, vector multiplet %.1f" % (
    G_units["weyl"], G_units["vector"], 2 + G_units["weyl"], G_units["vector"] + G_units["weyl"]))
OUT["C_gravity_units"] = G_units
# check scalar and Dirac a2 against exact S^4 spectra: heat trace K(t) = V/(16pi^2 t^2) * (n_c + t a2_density + ...)
def fit_a2(lam, deg, ncomp):
    ts = np.array([2e-4, 4e-4, 8e-4]); K = np.array([np.sum(deg * np.exp(-t * lam)) for t in ts])
    y = K * 16 * math.pi ** 2 * ts ** 2 / V4 - ncomp
    c = np.polyfit(ts, y, 2); return c[1]
nD = np.arange(0, 20000, dtype=float)
lam_D = (nD + 2) ** 2; deg_D = 2 * 4 * comb(nD + 3, 3)             # Dirac on S^4: +-(n+2), multiplicity 4 C(n+3,3) each sign
s_fit, d_fit = fit_a2(lam_s, deg_s, 1), fit_a2(lam_D, deg_D, 4)
say("C S^4 check: scalar a2 = %.4f (R/6 = 2), Dirac a2 = %.4f (4(R/6-R/4) = -4)" % (s_fit, d_fit))
OUT["C_S4_a2"] = dict(scalar=s_fit, dirac=d_fit)

# ---------------------------------------------------------------- D  supertrace theorem on a toy model
def toy(phi, q, lam=0.7, kap=0.4, mu=0.3, gU=0.6, xi=0.0, soft=None, Mg=0.0):
    """3 chiral fields (S, P, N) with U(1) charges q, W = lam S P N + kap S^3/3 + mu P N (gauge invariant if q_P + q_N = 0,
    q_S = 0).  Soft: masses m2_i, A-term A lam S P N, gaugino mass Mg.  Returns (Str M^2, pieces)."""
    soft = soft or dict(m2=[0, 0, 0], A=0.0)
    def V(x):
        z = x[:3] + 1j * x[3:]
        S, P, N = z
        W1 = np.array([lam * P * N + kap * S * S, lam * S * N + mu * N, lam * S * P + mu * P])
        D = gU * (np.sum(q * abs(z) ** 2) + xi)
        Vs = np.sum(np.array(soft["m2"]) * abs(z) ** 2) + 2 * (soft["A"] * lam * S * P * N).real
        return float(np.sum(abs(W1) ** 2) + 0.5 * D * D + Vs)
    x0 = np.concatenate([phi.real, phi.imag]); h = 1e-4; H = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            e = np.zeros(6); f = np.zeros(6); e[i] = h; f[j] = h
            H[i, j] = (V(x0 + e + f) - V(x0 + e - f) - V(x0 - e + f) + V(x0 - e - f)) / (4 * h * h)
    S, P, N = phi
    Wij = np.array([[2 * kap * S, lam * N, lam * P], [lam * N, 0, lam * S + mu], [lam * P, lam * S + mu, 0]])
    Mf = np.zeros((4, 4), dtype=complex); Mf[:3, :3] = Wij
    Mf[:3, 3] = Mf[3, :3] = math.sqrt(2) * gU * q * phi.conj(); Mf[3, 3] = Mg
    MV2 = 2 * gU ** 2 * np.sum(q ** 2 * abs(phi) ** 2)
    trS, trF = np.trace(H) / 2, np.trace(Mf.conj().T @ Mf).real   # z = (x+iy)/sqrt2 canonical: real-basis mass^2 = H/2
    D = gU * (np.sum(q * abs(phi) ** 2) + xi)
    return trS - 2 * trF + 3 * MV2, D
qs_ok, qs_bad = np.array([0.0, 1.0, -1.0]), np.array([0.0, 1.0, 1.0])
soft = dict(m2=[0.05, 0.11, 0.07], A=0.13)
rows = []
for k in range(25):
    phi = rng.normal(size=3) + 1j * rng.normal(size=3)
    phi *= 1.5 / np.linalg.norm(phi) * (0.2 + k / 10)
    s0 = toy(phi, qs_ok)[0]; s1 = toy(phi, qs_ok, soft=soft, Mg=0.9)[0]
    s2, D2 = toy(phi, qs_bad, kap=0.4, lam=0.0, mu=0.0)            # W = kap S^3/3 only (gauge invariant for any q_P, q_N)
    rows.append((s0, s1, s2, D2))
rows = np.array(rows)
exp_soft = 2 * sum(soft["m2"]) - 2 * 0.9 ** 2
say("D Str M^2(phi), Tr Q = 0, exact SUSY: mean %.2e, spread %.2e (expect 0)" % (rows[:, 0].mean(), rows[:, 0].std()))
say("D Str M^2(phi), Tr Q = 0, soft terms: mean %.5f spread %.1e (expect 2 sum m2 - 2 Mg^2 = %.5f, field independent)" % (rows[:, 1].mean(), rows[:, 1].std(), exp_soft))
say("D Str M^2(phi), Tr Q = 2: spread %.3f ; Str/(2 g D Tr Q) = %.4f +- %.1e (field DEPENDENT unless Tr Q = 0)" % (
    rows[:, 2].std(), np.mean(rows[:, 2] / (2 * 0.6 * rows[:, 3] * 2)), np.std(rows[:, 2] / (2 * 0.6 * rows[:, 3] * 2))))
OUT["D_supertrace_toy"] = dict(susy_mean=rows[:, 0].mean(), susy_std=rows[:, 0].std(), soft_mean=rows[:, 1].mean(), soft_std=rows[:, 1].std(),
                               soft_expected=exp_soft, trQ2_std=rows[:, 2].std(), trQ2_ratio=float(np.mean(rows[:, 2] / (2 * 0.6 * rows[:, 3] * 2))))
# MSSM content (Weyl/chiral multiplets per generation, hypercharge Y with Q = T3 + Y; GUT-normalised U(1): T1 = 3/5 Y^2)
chi = [("Q", 3, 2, 1 / 6), ("u", 3, 1, -2 / 3), ("d", 3, 1, 1 / 3), ("L", 1, 2, -1 / 2), ("e", 1, 1, 1)] * 3 + [("Hu", 1, 2, 1 / 2), ("Hd", 1, 2, -1 / 2)]
nuR = [("n", 1, 1, 0)] * 3
Nchi = sum(c * w for _, c, w, _ in chi); NchiR = Nchi + 3; NV = 8 + 3 + 1
TrY = sum(c * w * y for _, c, w, y in chi)
def bvals(fields, vectors=True):
    b3 = sum(w * 0.5 for _, c, w, _ in fields if c == 3) * 1 + sum(0 for _ in [])
    b3 = sum(w * 0.5 for _, c, w, y in fields if c == 3)
    b2 = sum(c * 0.5 for _, c, w, y in fields if w == 2)
    b1 = sum(c * w * y * y for _, c, w, y in fields) * 3 / 5
    if vectors:
        b3 -= 3 * 3; b2 -= 3 * 2
    return [b1, b2, b3]
bF, bChi = bvals(chi), bvals(chi, vectors=False)
say("D MSSM: N_chi = %d (+3 nu^c = %d), N_V = %d, Tr Y = %.1e (grav-U(1) anomaly) ; gravity units 3(N_chi - N_V) = %d > 0" % (Nchi, NchiR, NV, TrY, 3 * (NchiR - NV)))
say("D F^2 coefficients of the full supertrace action  ~ b_i = (%.2f, %.2f, %.2f): mixed signs -> one group has a ghost kinetic term" % tuple(bF))
say("D   chiral-multiplets-only supertrace: (%.2f, %.2f, %.2f): positive but non-unified (vs g1=g2=g3 at Lambda)" % tuple(bChi))
OUT["D_MSSM"] = dict(Nchi=Nchi, Nchi_with_nuR=NchiR, NV=NV, TrY=TrY, b_full=bF, b_chiral_only=bChi,
                     f2L2_over_MP2_graded=32 * math.pi ** 2 / (NchiR - NV), f2L2_over_MP2_CCM_min=math.pi ** 2 / 8)

# ---------------------------------------------------------------- E  split cutoff: f_B(0) = 0, f2_B = f2_F, f4_B = f4_F
fF = lambda u: np.exp(-u)
fB = lambda u: (2 * u - 0.5 * u * u) * np.exp(-u)
fBpos = lambda u: u * np.exp(-u)
MF, MB_, MBp = mom(fF), mom(fB), mom(fBpos)
say("E f_F = e^-u: %s ; f_B = (2u - u^2/2) e^-u: %s ; positive f_B = u e^-u: %s" % (
    {k: round(v, 6) for k, v in MF.items()}, {k: round(v, 6) for k, v in MB_.items()}, {k: round(v, 6) for k, v in MBp.items()}))
# field-dependent Lambda^2 term in the split action on the toy: f2_B * tr M_B^2 - f2_F * 2 tr M_F^+ M_F (+3 f2_B M_V^2)
OUT["E_split"] = dict(fF=MF, fB=MB_, fB_positive=MBp)

# ---------------------------------------------------------------- F  Dual-Zero ladder as Pauli-Villars
w0 = 0.927
eps = lambda n: w0 * (-1) ** n * float(n) ** (-n)
S_eps = sum(eps(n) for n in range(1, 40))
soph = quad(lambda x: x ** x, 0, 1)[0]
say("F sum_n eps(n) = %.10f ; -w0 * Int_0^1 x^x dx = %.10f (sophomore's dream) -> nonzero" % (S_eps, -w0 * soph))
# ladder cutoff f(u) = sum_n eps(n) g(u / s_n): f_k = sum eps(n) s_n^{k/2} g_k ; gravity/scalar ratio from section A is moment independent
sn = lambda n: float(n) ** 2
f2_ladder = sum(eps(n) * sn(n) for n in range(1, 40)); f0_ladder = S_eps
say("F ladder with s_n = n^2: f2 = %.6f, f0 = %.6f; both gravity and scalar Lambda^2 terms scale with the same f2" % (f2_ladder, f0_ladder))
OUT["F_dualzero"] = dict(sum_eps=S_eps, sophomore=soph, f2_ladder_sn_n2=f2_ladder)
json.dump(OUT, open(os.path.join(HERE, "results_mech92.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_mech92.txt"), "w").write("\n".join(LOG) + "\n")
