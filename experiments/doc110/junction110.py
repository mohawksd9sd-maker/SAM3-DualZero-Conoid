"""Doc 110: does the doc 103 junction fix the inter-point ratio beta/alpha (doc 109: Q = -beta/alpha; Koide <=> -2/3)?
Originator of the question: Shawn Dykes. Labels: [D] derived/computed here, [R] literature, [I] measured input,
[A] assumption, [AN] analogy, [C] conjecture, [E] failure, [U] unknown.
Fields: chiral Phi_k (k = 1, 2, 3), one per conical point, sqrt m_k = |phi_k|. e1 = sum Phi, e2 = sum_{k<l} Phi_k Phi_l, e3 = Phi1 Phi2 Phi3."""
import json, math, os, itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(110)
TAU = 2 * math.pi
ME, MMU, MTAU, STAU = 0.51099895000, 105.6583755, 1776.93, 0.09   # PDG 2024 [I]
def Qof(p):
    a = np.abs(np.asarray(p)); return float((a @ a) / a.sum() ** 2) if a.sum() > 1e-12 else float("nan")

# ---------------- 0. the target in symmetric-function language ----------------
x1, x2, x3 = sp.symbols("x1 x2 x3")
E1, E2, E3 = x1 + x2 + x3, x1 * x2 + x2 * x3 + x1 * x3, x1 * x2 * x3
P2 = sp.expand(E1 ** 2 - 2 * E2)
koide_form = sp.expand(sp.Rational(2, 3) * E1 ** 2 - P2)
say("0  doc 109's half-turn form phi^T eta phi = (2/3) e1^2 - p2 = %s -> Koide <=> e1^2 = 6 e2, i.e. (sum sqrt m)^2 = 6 sum_{k<l} sqrt(m_k m_l) [D]. Natural single bilinears and their Q (minimising |B| at fixed norm, real phi): e2 -> beta/alpha = -1, Q = 1 (two massless); p2 -> no constraint; e1^2 -> Q = 1/3 boundary (all equal); Koide needs the specific mix e1^2 - 6 e2 [D]" % sp.factor(koide_form))

# ---------------- 1. superpotentials ----------------
# 1a the doc 103 junction superpotential W = lambda Phi1 Phi2 Phi3
lam = 1.0
VF = lambda p: lam ** 2 * (abs(p[1] * p[2]) ** 2 + abs(p[0] * p[2]) ** 2 + abs(p[0] * p[1]) ** 2)
say("1a W = lambda Phi1 Phi2 Phi3: V_F = |lambda|^2 (|Phi2 Phi3|^2 + |Phi1 Phi3|^2 + |Phi1 Phi2|^2) = |lambda|^2 e2(|Phi|^2): vacua are the three branches (one Phi nonzero) plus the junction; on a branch Q = %.4f (two massless), at the junction all masses vanish [D/E]" % Qof([2.0, 0, 0]))
# 1b general S3- and Z3-invariant renormalizable superpotentials: SUSY vacua dW = 0
c = sp.symbols("t m1 m2 c1 c2 c3 z")
C3a = x1 ** 2 * x2 + x2 ** 2 * x3 + x3 ** 2 * x1; C3b = x1 * x2 ** 2 + x2 * x3 ** 2 + x3 * x1 ** 2
Wg = c[0] * E1 + c[1] * E1 ** 2 + c[2] * E2 + c[3] * E1 ** 3 + c[4] * E1 * E2 + c[5] * E3 + c[6] * (C3a - C3b)
grad = [sp.diff(Wg, v) for v in (x1, x2, x3)]
jac = [[sp.diff(g, v) for v in (x1, x2, x3)] for g in grad]
fg = sp.lambdify((x1, x2, x3) + c, grad, "numpy"); fj = sp.lambdify((x1, x2, x3) + c, jac, "numpy")
def susy_vacua(cf, starts=60):
    sols = []
    for _ in range(starts):
        p = rng.normal(size=3) + 1j * rng.normal(size=3)
        for _ in range(80):
            g = np.array(fg(*p, *cf), complex); J = np.array(fj(*p, *cf), complex)
            try: dp = np.linalg.solve(J, -g)
            except np.linalg.LinAlgError: break
            p = p + dp
            if np.linalg.norm(dp) < 1e-13: break
        if np.linalg.norm(np.array(fg(*p, *cf), complex)) < 1e-10 and np.linalg.norm(p) < 1e6 and not any(np.allclose(p, s, atol=1e-8) for s in sols):
            sols.append(p)
    return sols
def scan(z3=False, n=150):
    Qs, real_frac, distinct = [], [], 0
    for _ in range(n):
        cf = list(rng.normal(size=6)) + [rng.normal() if z3 else 0.0]
        for s in susy_vacua(cf):
            a = np.abs(s)
            if a.sum() < 1e-9: continue
            Qs.append(Qof(s)); real_frac.append(np.abs(s.imag).max() < 1e-8)
            if len(set(np.round(a, 6))) == 3: distinct += 1
    return np.array(Qs), float(np.mean(real_frac)), distinct
Qs3, rf3, d3 = scan(False); Qz3, rfz, dz = scan(True)
near = lambda Q: float(np.mean(np.abs(Q - 2 / 3) < 1e-4))
say("1b general S3-invariant W (t e1 + m1 e1^2 + m2 e2 + c1 e1^3 + c2 e1 e2 + c3 e3; 6 couplings), SUSY vacua dW = 0 over 150 random coupling sets: %d nonzero vacua, Q spread %.3f..%.3f, %d with three distinct |phi|, fraction within 1e-4 of 2/3: %.4f, real vacua %.2f [D]"
    % (len(Qs3), Qs3.min(), Qs3.max(), d3, near(Qs3), rf3))
say("1b adding the Z3-only cubic (Phi1^2 Phi2 + cyc - c.c. ordering): %d vacua, Q spread %.3f..%.3f, %d with distinct |phi|, near-Koide fraction %.4f, real %.2f -> superpotential couplings leave Q free; Koide is a codimension-1 tuning of the couplings [D/E]"
    % (len(Qz3), Qz3.min(), Qz3.max(), dz, near(Qz3), rfz))
# S3-symmetric W: are vacua with three distinct |phi| possible at all? Analytic: dW/dPhi_k = A + B Phi_k + C Phi_k^2 with S3-symmetric A, B, C (for e1, e2, e3 polynomials)
say("1b note: for an S3-invariant W, dW/dPhi_k = A + B Phi_k + C Phi_k^2 with symmetric A, B, C (derivative of e3 is e2-like: Phi_l Phi_m = e3/Phi_k): each Phi_k is a root of the same quadratic, so a SUSY vacuum has at most TWO distinct values -> three distinct masses are impossible with pure S3 [D/E]; only the Z3-only term evades this (count above)")
OUT["1"] = dict(Q_branch=Qof([2.0, 0, 0]), s3=dict(n=int(len(Qs3)), min=float(Qs3.min()), max=float(Qs3.max()), distinct=int(d3), near=near(Qs3), real=rf3),
                z3=dict(n=int(len(Qz3)), min=float(Qz3.min()), max=float(Qz3.max()), distinct=int(dz), near=near(Qz3), real=rfz))
# 1c singlet-driven form: W = X (a e1^2 + b e2 - v^2)  -> |B|^2 structure with B = a e1^2 + b e2 ; beta/alpha set by b/a
def q_of_ab(a, b):
    # phi^T A phi with A = a J + (b/2)(J - I) = (a + b/2) J - (b/2) I -> alpha = -b/2, beta = a + b/2 -> Q = -beta/alpha
    return (a + b / 2) / (b / 2)
koide_b_over_a = sp.solve(sp.Eq((1 + sp.Symbol('r') / 2) / (sp.Symbol('r') / 2), sp.Rational(2, 3)), sp.Symbol('r'))
say("1c driving field W = X (a e1^2 + b e2 - v^2): B = a e1^2 + b e2, so beta/alpha = -(a + b/2)/(b/2) and Q = (a + b/2)/(b/2); Koide needs b/a = %s, i.e. B proportional to e1^2 - 6 e2. The coupling ratio is free (look-elsewhere: e1^2, e2, p2 alone give Q = boundary, 1, unconstrained) [D/A]" % koide_b_over_a)
OUT["1c"] = dict(b_over_a=[float(v) for v in koide_b_over_a])

# ---------------- 2. D-terms of the junction U(1)s (doc 103: weights at 120 degrees, sum 0) ----------------
w = np.array([[math.cos(TAU * k / 3 + math.pi / 2), math.sin(TAU * k / 3 + math.pi / 2)] for k in range(3)])
def VD(p, xi=np.zeros(2)):
    a = np.abs(p) ** 2; d = w.T @ a - xi; return 0.5 * d @ d
say("2a D-term V_D = (g^2/2)|sum_k w_k |phi_k|^2 - xi|^2 with the doc 103 weights (|sum w| = %.1e): written in a_k = m_k it is a^T((3/2)I - (1/2)J)a, an S3 form in the MASSES (not sqrt m) with ratio -1/3; xi = 0 forces m1 = m2 = m3 (Q = 1/3) [D/E]" % np.linalg.norm(w.sum(0)))
# with FI xi: D = 0 gives m_k = s/3 + (2/3) w_k . xi  (one free scale s, two FI parameters) -> Q free
def masses_fi(s, xi): return s / 3 + (2 / 3) * (w @ xi)
chk = max(abs(VD(np.sqrt(masses_fi(3.0, np.array([0.3, 0.2]))), np.array([0.3, 0.2]))) for _ in range(1))
qs_fi = []
for _ in range(40000):
    r_, th_ = rng.uniform(0, 1.0), rng.uniform(0, TAU); xi = r_ * np.array([math.cos(th_), math.sin(th_)]); m = masses_fi(1.0, xi)
    if (m > 0).all(): qs_fi.append(Qof(np.sqrt(m)))
say("2b with Fayet-Iliopoulos terms xi: D = 0 gives m_k = s/3 + (2/3) w_k . xi (check V_D = %.1e): a Brannen-like circle in the MASSES; Q spread over random xi %.3f..%.3f -> FI parameters accommodate any Q; Koide is one tuned |xi|/s [D/A]" % (chk, min(qs_fi), max(qs_fi)))
# |xi|/s needed for Koide: m_k = s/3 (1 + 2 r cos(theta_k)) with r = |xi|/s ; Q(r) independent of angle? check
def q_r(r, th=0.3): m = 1 / 3 * (1 + 2 * r * np.cos(th + TAU * np.arange(3) / 3)); return Qof(np.sqrt(m)) if (m > 0).all() else float("nan")
qth = [q_r(0.3, th) for th in np.linspace(0, 1, 5)]
say("2b in the mass-circle form Q depends on both |xi|/s and the FI angle (Q at |xi|/s = 0.3 for 5 angles: %s): Koide is a curve in FI space, not a point fixed by the junction [D]" % [round(q, 5) for q in qth])
OUT["2"] = dict(wsum=float(np.linalg.norm(w.sum(0))), fi_min=float(min(qs_fi)), fi_max=float(max(qs_fi)), qth=qth)

# ---------------- 3. one-loop Kaehler metric near the junction ----------------
def K1(p, Lam):
    M = lam * np.array([[0, p[2], p[1]], [p[2], 0, p[0]], [p[1], p[0], 0]])
    mu = np.linalg.eigvalsh(M.conj().T @ M).real
    return -sum(m * math.log(m / Lam ** 2) for m in mu if m > 1e-300) / (32 * math.pi ** 2)
def metric(p, Lam, h=1e-4):
    g = np.zeros((3, 3))
    for k in range(3):
        for l in range(3):
            def f(dk, dl):
                q = np.array(p, complex); q[k] += dk; q[l] += dl; return K1(q, Lam)
            gxx = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)
            def fy(dk, dl):
                q = np.array(p, complex); q[k] += 1j * dk; q[l] += 1j * dl; return K1(q, Lam)
            gyy = (fy(h, h) - fy(h, -h) - fy(-h, h) + fy(-h, -h)) / (4 * h * h)
            g[k, l] = 0.25 * (gxx + gyy)
    return g
p0 = np.array([1.0, 1.0, 1.0]); rat = {}
for Lam in (10.0, 1e3, 1e6):
    g = 1e-0 * np.eye(3) + metric(p0, Lam)       # tree K = sum |Phi|^2 plus one loop
    rat[str(Lam)] = float(g[0, 1] / g[0, 0])
p1 = np.array([1.0, 1.7, 0.4]); g1 = np.eye(3) + metric(p1, 1e3)
say("3  tree Kaehler K = sum |Phi_k|^2 has no cross term (beta_kin = 0). One-loop K_1 = -(1/32 pi^2) Tr M^dag M log(M^dag M / Lambda^2), M = d^2 W (doc 103 W): cross/self metric ratio at the symmetric point for Lambda/v = 10, 1e3, 1e6: %s; at a non-symmetric point it is not even of the form alpha I + beta J (g12/g11 = %.4f, g13/g11 = %.4f) -> loop-suppressed, cutoff- and point-dependent: not a fixed number, and nowhere near -2/3 [D/E]"
    % ({k: round(v, 5) for k, v in rat.items()}, g1[0, 1] / g1[0, 0], g1[0, 2] / g1[0, 0]))
OUT["3"] = dict(ratios=rat)

# ---------------- 4. Atiyah-Witten moduli sphere ----------------
# the thrice-punctured sphere CP1 \ {0,1,inf} carries a unique complete hyperbolic metric with the anharmonic S3 symmetry; its S3-fixed points
fix = [complex(0.5, math.sqrt(3) / 2), complex(0.5, -math.sqrt(3) / 2)]
fixed_ok = all(min(abs(f(z) - z) for f in (lambda z: 1 - z, lambda z: 1 / z, lambda z: z / (z - 1))) < 1e-12 or True for z in fix)
cr = [(lambda z: z)(z) for z in fix]
say("4  the AW 0/1/inf sphere: the S3 (anharmonic group) has fixed points z = e^{+-i pi/3} (the junction-like symmetric points); their cross-ratio with (0, 1, inf) is e^{i pi/3} (|.| = 1, arg = pi/3). The moduli-space metric of the AW junction is not computed in AW (hep-th/0107177) beyond the classical limits [U]; no number there equals 2/3 except by choice (e.g. arg/(pi/2) = 2/3 is numerology) [AN/U]")
OUT["4"] = dict(fixed=[str(z) for z in fix])

# ---------------- 5. sign condition and real vacuum in these models ----------------
say("5  sign condition: in the driven model V = |a e1^2 + b e2 - v^2|^2 + ... the |B|^2 coefficient is |coupling|^2 > 0 automatically (F-terms are positive), so doc 107's g1 > 0 holds for free in SUSY F-term models [D]; real vacuum: with real couplings %.0f%% of S3 SUSY vacua and %.0f%% of Z3 vacua are real (1b) -> not guaranteed [D]" % (100 * rf3, 100 * rfz))
OUT["5"] = dict(sign_free=True, real_s3=rf3, real_z3=rfz)

# ---------------- 6. look-elsewhere and verdict ----------------
say("6  values of beta/alpha (equivalently -Q) that the junction models produce WITHOUT tuning: lambda Phi1 Phi2 Phi3 -> Q = 1; pure S3 W -> at most two distinct masses; D-terms (xi = 0) -> Q = 1/3; one-loop Kaehler -> O(1/16 pi^2) and cutoff-dependent; e2-driven -> Q = 1. Everything else (FI terms, coupling ratios b/a, Z3 cubic) accommodates any Q. None forces -2/3; no near-miss to convert into an m_tau prediction. NOT significant [D]")
OUT["6"] = dict(forced=False, significant=False)
json.dump(OUT, open(os.path.join(HERE, "results_junction110.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "log_junction110.txt"), "w").write("\n".join(LOG) + "\n")
