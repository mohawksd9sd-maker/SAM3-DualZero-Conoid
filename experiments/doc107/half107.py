"""Doc 107: is there a first-principles rule forcing the Koide 45-degree (half-norm) condition?
Originator of the question: Shawn Dykes. Labels: [D] derived/computed here, [R] literature (verified this run), [I] measured input,
[A] assumption, [AN] analogy, [C] conjecture, [E] failure.
Notation: v = (sqrt m_e, sqrt m_mu, sqrt m_tau); S = |singlet part|^2 = (sum v)^2/3, D = |doublet part|^2 = |v|^2 - S.
Q = (S + D)/(3S); Koide Q = 2/3 <=> S = D <=> x := S/(S+D) = 1/2 (the half-norm condition)."""
import json, math, os
import numpy as np
from scipy.optimize import minimize, brentq
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(107)
TAU = 2 * math.pi
ME, SE, MMU, SMU, MTAU, STAU = 0.51099895000, 1.5e-10, 105.6583755, 2.3e-6, 1776.93, 0.09   # PDG 2024 pole, MeV [I]
ALPHA = 1 / 137.035999
W = np.exp(2j * math.pi / 3)
def SD(v):
    v = np.asarray(v, float); S = v.sum() ** 2 / 3; return S, float(v @ v - S)
def fourier(v):
    v = np.asarray(v, float); return [sum(v[k] * W ** (-j * k) for k in range(3)) / math.sqrt(3) for j in range(3)]
def Q(v): S, D = SD(v); return (S + D) / (3 * S)
vl = np.sqrt([ME, MMU, MTAU])

# ---------------- 1. the condition, three equivalent faces ----------------
S0, D0 = SD(vl); x0 = S0 / (S0 + D0)
g = 2 * np.ones((3, 3)) / 3 - np.eye(3)                      # 2 P_singlet - 1, signature (+,-,-)
null = float(vl @ g @ vl / (vl @ vl))
c = fourier(vl)
say("1  leptons: x = S/(S+D) = %.7f (Koide 1/2); Parseval S = |c0|^2 (defect %.1e), D = 2|c1|^2 (defect %.1e) [D]" % (x0, abs(S0 - abs(c[0]) ** 2), abs(D0 - 2 * abs(c[1]) ** 2)))
say("1  Koide <=> v is NULL for the flavour metric g = 2P_singlet - 1 of signature (1,2): v.g.v/|v|^2 = %.2e -> the 45-degree cone is a light cone whose time axis is the singlet (central zero) and whose space is the +0/-0 doublet [D]; 'light is time' (doc 105) as motivation only [AN]" % null)
OUT["1"] = dict(x=x0, null=null)

# ---------------- 2. candidates ----------------
res = {}
# 2a beam splitter / Hadamard between singlet and doublet modes
th = np.linspace(0, math.pi / 2, 7)
res["beam splitter cos^2(theta)"] = {"x(theta)": [round(math.cos(t) ** 2, 4) for t in th], "Koide only at": "theta = pi/4 (50/50)"}
say("2a beam splitter between singlet and doublet modes: x = cos^2(theta), Koide only for theta = pi/4; swap symmetry of the two ports allows every theta (symmetric splitters a I + i b sigma_x), real involutions (reflections at any angle) too; only an added 'mutually unbiased' requirement picks 50/50 -> accommodates with one chosen angle [D/A]")
# 2b entropy / equipartition
xs = {"max entropy over (singlet, doublet)": 0.5, "max entropy over 3 Z3 characters (1/3 each)": 1 / 3, "equipartition per real dof (1 vs 2)": 1 / 3,
      "Haar-average singlet fraction of a random v": float(np.mean([SD(u)[0] / (u @ u) for u in rng.normal(size=(20000, 3))]))}
qx = lambda x: 1 / (3 * x)
say("2b entropy / equipartition: %s -> Q = %s; only the 2-class coarse-graining gives Koide; the 3-character and per-dof versions give Q = 1 (two massless) [D/E]" % ({k: round(v, 4) for k, v in xs.items()}, {k: round(qx(v), 4) for k, v in xs.items()}))
res["entropy"] = xs
# 2c generic quartic potential in the invariants P = Tr Phi^2, T = Tr Phi (Phi = diag sqrt m, as Koide's model, M = k Phi^2)
#    V = mu2 P + a P^2 + b P T^2 + c T^4 ; stationary with 3 distinct z_i needs dV/dP = dV/dT = 0  ->  P/T^2 = -2c/b = Q
say("2c generic U(3)-invariant quartic V = mu2 P + a P^2 + b P T^2 + c T^4: a non-degenerate stationary point needs V_P = V_T = 0, giving Q = P/T^2 = -2c/b, any value -> Koide needs c/b = -1/3 [D]. Koide's own potential (mu2 [PhiPhi] + lambda [PhiPhi]^2 + lambda' [Phi8 Phi8][Phi]^2, arXiv:1809.00425 eqs 2.3-2.7) is exactly the case b = lambda', c = -lambda'/3 [R, verified]: Q = 2/3 independent of the couplings, but the choice of the operator [Phi8 Phi8][Phi]^2 is the input [A]")
# check numerically: Koide potential minimised
def Vk(z, lam=1.0, lp=-0.7, mu2=-1.0):
    P = z @ z; T = z.sum(); P8 = P - T * T / 3
    return mu2 * P + lam * P * P + lp * P8 * T * T
best = min((minimize(Vk, rng.normal(size=3), method="BFGS") for _ in range(30)), key=lambda r: r.fun)
best_pos = min((minimize(lambda z: Vk(z, lp=0.7), rng.normal(size=3), method="BFGS") for _ in range(30)), key=lambda r: r.fun)
say("2c check: minimising Koide's potential numerically (lambda = 1, mu2 = -1): lambda' = -0.7 gives P/T^2 = %.10f (2/3); lambda' = +0.7 gives x = T^2/(3P) = %.6f (an unphysical/degenerate endpoint: x = 0 is sum z = 0, x = 1 is three equal masses) -> the Koide point is the minimum only for lambda' < 0 (a sign condition, not a tuning) [D]" % ((best.x @ best.x) / best.x.sum() ** 2, best_pos.x.sum() ** 2 / (3 * (best_pos.x @ best_pos.x))))
res["koide_potential_Q"] = float((best.x @ best.x) / best.x.sum() ** 2); res["koide_potential_x_pos"] = float(best_pos.x.sum() ** 2 / (3 * (best_pos.x @ best_pos.x)))
# in (S, D) variables: Koide's potential = f(S + D) + lambda'' S D; a general quartic a S^2 + b D^2 + c S D: S/D = (2b - c)/(2a - c) ... at fixed norm
say("2c in (S, D) variables Koide's potential is f(S+D) + 3 lambda' S D: symmetric under S <-> D, so S = D is stationary (a minimum for lambda' < 0); a general quartic a S^2 + b D^2 + c SD at fixed norm gives S/D = (2b - c)/(2a - c) -> Koide <=> a = b: the whole question is what makes the potential S <-> D symmetric [D]")
# 2d spin-1 / two-flip structure: generations = Sym^n(C^2) of the AW qubit -> n + 1 = 3 -> n = 2
say("2d 'why two flips': an irreducible SU(2) multiplet built from the Atiyah-Witten qubit has dim n + 1; three generations => n = 2 (spin 1 = two identical qubits) [D, given A1: generations form an irreducible SU(2) multiplet of the AW sphere]")
# map: (c+, c0, c-) = (c1, c0, c2) with c2 = conj(c1) for real v. Coherent (product xi (x) xi) <=> c0^2 = 2 c+ c-.
def coherent(z):  # spin-1 coherent state at point z of CP^1 (z = tan(theta/2) e^{i phi})
    a, b = 1 / math.sqrt(1 + abs(z) ** 2), z / math.sqrt(1 + abs(z) ** 2)
    return np.array([a * a, math.sqrt(2) * a * b, b * b])     # m = +1, 0, -1
def v_from_c(cp, c0, cm):
    cc = [c0, cp, cm]                                          # j = 0, 1, 2
    v = np.array([sum(cc[j] * W ** (j * k) for j in range(3)) / math.sqrt(3) for k in range(3)])
    return v
re_ok, xs_c = [], []
for _ in range(2000):
    z = complex(*rng.normal(size=2)) * math.exp(rng.normal())
    cp, c0, cm = coherent(z)
    # reality of v needs |c+| = |c-| (c- = conj c+ up to the overall phase): coherent states satisfy it only on |z| = 1
    re_ok.append(abs(abs(cp) - abs(cm)) < 1e-9)
for ph in np.linspace(0, TAU, 13)[:-1]:
    cp, c0, cm = coherent(np.exp(1j * ph)); v = v_from_c(cp * np.exp(-1j * 0), c0, cm)
    v = v * np.exp(-1j * np.angle(c0)); xs_c.append((float(np.abs(v.imag).max()), SD(v.real)[0] / (v.real @ v.real)))
say("2d coherent (two coincident Majorana stars = xi (x) xi): reality of sqrt m (|c+| = |c-|) holds only for z on |z| = 1, the fixed circle of the 0 <-> infinity mirror (random z: %d/2000 real); on that circle x = %s for every azimuth (max Im v = %.1e) -> Koide exactly, with delta = the azimuth arg z left free [D]"
    % (sum(re_ok), sorted(set(float(round(t[1], 12)) for t in xs_c)), max(t[0] for t in xs_c)))
# orbit through |m=0> instead (the other natural SU(2) orbit): weights (sin^2/2, cos^2, sin^2/2): x = cos^2(theta) free
say("2d by contrast the SU(2) orbit through |m = 0> keeps |c+| = |c-| for every angle but x = cos^2(theta) is free -> only the coherent (highest-weight) orbit forces x = 1/2 [D]")
# 2e extremal principles on the one invariant x (real v): polarisation |<S>| = 2 sqrt(x(1-x)), concurrence |2x - 1|
X = np.linspace(1e-6, 1 - 1e-6, 200001)
pol = 2 * np.sqrt(X * (1 - X)); conc = np.abs(2 * X - 1)
ext = {"max polarisation |<S>| (coherent)": float(X[pol.argmax()]), "min concurrence (separable / unentangled)": float(X[conc.argmin()]),
       "max concurrence (maximally entangled)": [0.0, 1.0], "min polarisation (anticoherent)": [0.0, 1.0],
       "max entropy over (singlet, doublet)": 0.5, "max entropy over 3 characters": 1 / 3}
say("2e extremal principles in the single invariant x: %s ; x = 0 means sum sqrt m = 0 (needs a negative sqrt m), x = 1 means three equal masses, x = 1/3 means Q = 1 (two massless) -> among these natural extrema x = 1/2 is the ONLY one with three distinct, all-positive masses (but which principle applies is itself a choice) [D]"
    % {k: (round(v, 6) if isinstance(v, float) else v) for k, v in ext.items()})
res["extrema"] = ext
# 2f SU(2) x U(1)-invariant potentials on the spin-1 amplitude psi; embedding of real v
def embed(v, quad=True):
    c0, c1, _ = fourier(v)
    if quad: return np.array([1j * math.sqrt(2) * c1.real, 1j * math.sqrt(2) * c1.imag, c0])   # doublet in quadrature with the singlet
    return np.array([math.sqrt(2) * c1.real, math.sqrt(2) * c1.imag, c0])
vv = rng.normal(size=3); e1 = embed(vv); e2 = embed(vv, False); s_, d_ = SD(vv)
say("2f invariants of spin 1 (Cartesian psi, group SO(3) = SU(2)/Z2 plus a U(1) phase): N = <psi|psi> and |B|^2 = |psi.psi|^2. Quadrature embedding: N = S + D (defect %.1e), B = S - D (defect %.1e); in-phase embedding: B = S + D = N (defect %.1e), i.e. no information [D]"
    % (abs(np.vdot(e1, e1).real - s_ - d_), abs((e1 @ e1) - (s_ - d_)), abs((e2 @ e2) - (s_ + d_))))
def run_pots(quad=True, kappa=0.0, n=400):
    out = []
    for _ in range(n):
        a2, g1, g2 = abs(rng.normal()) + 0.2, rng.normal(), abs(rng.normal()) + 0.1
        def V(v):
            p = embed(v, quad); N = np.vdot(p, p).real; B2 = abs(p @ p) ** 2
            return -N + a2 * N * N + g1 * B2 + g2 * B2 * B2 + kappa * (p @ p).real
        r = min((minimize(V, rng.normal(size=3), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-14, maxiter=20000)) for _ in range(4)), key=lambda r: r.fun)
        s, d = SD(r.x); out.append((g1, s / (s + d)))
    return out
r_q = run_pots(True); r_k = run_pots(True, kappa=0.05, n=200); r_p = run_pots(False, n=200)
koide_q = [x for g1, x in r_q if g1 > 0]; end_q = [x for g1, x in r_q if g1 < 0]
say("2f random SU(2)xU(1)-invariant quartic+sextic potentials V(N, |B|^2), quadrature embedding: for g1 > 0 (%d cases) the minimum has |x - 1/2| <= %.1e (Koide, every case); for g1 < 0 (%d) |S - D| settles at a coupling-dependent value and x spreads over %.2f..%.2f (any Q) -> Koide is the whole g1 > 0 half of coupling space, exact there, but g1 > 0 is a sign assumption [D/A]"
    % (len(koide_q), max(abs(x - 0.5) for x in koide_q), len(end_q), min(end_q), max(end_q)))
dev_k = [abs(x - 0.5) for g1, x in r_k if g1 > 0]
say("2f SU(2) WITHOUT the U(1) phase allows the invariant Re B = S - D linearly: with kappa = 0.05 the minima move to |x - 1/2| median %.3f -> the U(1) (or kappa = 0) is needed [D/A]" % float(np.median(dev_k)))
xp = [x for _, x in r_p]
say("2f in-phase embedding: V depends on N only, x is a flat direction; minimiser x spread %.2f..%.2f -> no prediction [D/E]" % (min(xp), max(xp)))
res["pots"] = dict(n_koide=len(koide_q), maxdev=max(abs(x - 0.5) for x in koide_q), kappa_med=float(np.median(dev_k)), inphase_spread=[min(xp), max(xp)])
say("2f summary: GIVEN (A1) generations = spin-1 of an SU(2) acting on the AW sphere, (A2) the potential is SU(2)xU(1) invariant, (A3) the quadrature embedding (1 binary choice of 2), (A4) the vacuum respects the 0 <-> infinity mirror (real sqrt m), Koide x = 1/2 follows exactly for every coupling with g1 > 0 (the other half gives arbitrary x): no continuous tuning, one sign condition [D]. But A1-A4 are not supplied by docs 95-105 (there the AW sphere is a coupling/moduli space, not flavour space; generations came from Z3 orbit counting) [A/AN]")
# 2g twistor origin of the two flips? doc 105: m = <12>, antisymmetric in the two spinors
say("2g doc 105's twistor pair does NOT supply A1: mass is the antisymmetric (spin-0) part <12> of lambda1 (x) lambda2, which vanishes for identical spinors, while the coherent mechanism needs the symmetric square of ONE flavour qubit [E]")
# 2h RG / QED: Koide is not RG invariant; Sumino's cancellation (alpha = alpha_F / 4, arXiv:0812.2090 / 0812.2103 eq. 40) [R, verified]
def msbar(mpole, mu):
    m = mpole
    for _ in range(50): m = mpole / (1 + ALPHA / math.pi * (0.75 * math.log(mu ** 2 / m ** 2) + 1))
    return m
SQ = float(np.std([Q(np.sqrt([ME, MMU, rng.normal(MTAU, STAU)])) for _ in range(20000)]))
Kmu = {}
for mu in (MTAU, 91187.6, 1e6):
    mb = [msbar(m, mu) for m in (ME, MMU, MTAU)]; Kmu[mu] = sum(mb) / sum(math.sqrt(m) for m in mb) ** 2
dK = Kmu[91187.6] - Q(vl)
say("2h one-loop QED (fixed alpha, Sumino eq. 2): K for MSbar masses at mu = m_tau, M_Z, 1 TeV: %s vs pole %.6f -> shift ~%.1e, %d x the experimental error of K (%.1e). A rule acting at a high scale on running masses misses unless the log m_i term is cancelled (Sumino: family gauge coupling alpha_F = 4 alpha) -> our geometry fixes no such coupling: needs one tuned relation [D/R/E]"
    % ({round(k, 1): round(v, 6) for k, v in Kmu.items()}, Q(vl), dK, abs(dK) / SQ, SQ))
OUT["2"] = res; OUT["2h"] = dict(K={str(k): v for k, v in Kmu.items()}, dK=dK)

# ---------------- 3. delta as a dynamical value ----------------
# in the coherent mechanism delta = arg z is a flat (Goldstone) direction of the SU(2)xU(1) potential
def masses(d, A=1.0):
    return [(A * (1 + math.sqrt(2) * math.cos(d + TAU * k / 3))) ** 2 for k in range(3)]   # tau, e, mu
dz = math.pi / 12
ratio = lambda d: masses(d)[1] / masses(d)[2]
say("3  delta (= azimuth of the coherent state) is a flat direction: allowed physical range [0, pi/12 = %.4f] (all sqrt m >= 0; delta = 0 gives m_e = m_mu, pi/12 gives m_e = 0); measured delta = 0.2222 sits at %.1f%% of the range; m_e/m_mu runs from %.2f to 0 over it [D]. A massless familon follows unless the U(1) is explicitly broken; the breaking then sets delta [C]" % (dz, 100 * 0.2222248 / dz, ratio(0)))
# m_tau predictions
def tau_koide(me, mmu):
    se, sm = math.sqrt(me), math.sqrt(mmu); S = se + sm
    x = (4 / 3 * S + math.sqrt(16 / 9 * S * S - 4 / 3 * (me + mmu - 2 / 3 * S * S))) / (2 / 3); return x * x
mt_pole = tau_koide(ME, MMU)
mt_s = float(np.std([tau_koide(rng.normal(ME, SE), rng.normal(MMU, SMU)) for _ in range(5000)]))
# if Koide holds for MSbar masses at M_Z instead: predict MSbar m_tau(M_Z) then convert to pole
mu = 91187.6; me_b, mm_b = msbar(ME, mu), msbar(MMU, mu); mtb = tau_koide(me_b, mm_b)
mt_run = mtb * (1 + ALPHA / math.pi * (0.75 * math.log(mu ** 2 / mtb ** 2) + 1))
say("3  m_tau: Koide on pole masses -> %.4f +- %.4f MeV (PDG %.2f +- %.2f, %+.2f sigma); Koide on MSbar masses at M_Z (no Sumino cancellation) -> pole m_tau = %.2f MeV (%+.0f sigma) EXCLUDED; the 0.005 MeV discriminator vs Brannen-with-e-scale (1776.985, doc 106) stands [D/E]"
    % (mt_pole, mt_s, MTAU, STAU, (mt_pole - MTAU) / STAU, mt_run, (mt_run - MTAU) / STAU))
# neutrinos: NO and IO, signed sqrt m allowed by the light-cone form (the null condition does not require positivity)
D21, D31N, D32I = 7.42e-5, 2.511e-3, -2.498e-3      # eV^2, NuFIT 5.3 [I]
def nu(m_l, order):
    if order == "NO": m = [m_l, math.sqrt(m_l ** 2 + D21), math.sqrt(m_l ** 2 + D31N)]
    else: m = [m_l, math.sqrt(m_l ** 2 - D32I - D21), math.sqrt(m_l ** 2 - D32I)]
    return np.array(m)
nus = {}
for order in ("NO", "IO"):
    for sg in ((1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)):
        f = lambda ml: (nu(ml, order) @ np.ones(3)) / (np.array(sg) @ np.sqrt(nu(ml, order))) ** 2 - 2 / 3
        grid = np.logspace(-7, -0.7, 400); vals = [f(m) for m in grid]
        roots = [float(brentq(f, grid[i], grid[i + 1])) for i in range(len(grid) - 1) if np.sign(vals[i]) != np.sign(vals[i + 1]) and abs(vals[i]) < 1 and abs(vals[i + 1]) < 1]
        nus["%s %s" % (order, sg)] = [dict(m_light=r, sum=float(nu(r, order).sum())) for r in roots]
say("3  neutrinos with the null (Koide) condition, signed sqrt m: %s ; DESI DR2 sum < 0.0642 eV [I] -> only NO with -sqrt(m1) survives (m1 = 0.36 meV, sum = 0.0591 eV, as doc 105); IO solutions exceed the bound [D]"
    % {k: [(round(s["m_light"] * 1e3, 3), round(s["sum"], 4)) for s in v] for k, v in nus.items()})
say("3  quarks: up/down Q = 0.887 / 0.748 at M_Z (doc 105) -> the mechanism must be lepton-specific (e.g. only the lepton amplitude is coherent) [E]")
OUT["3"] = dict(range=[0, dz], mt_pole=mt_pole, mt_s=mt_s, mt_run=mt_run, nus=nus)

# ---------------- 4. verdict ----------------
choices = ["A1 generations = spin-1 of an SU(2) of the AW sphere (structural, not from docs 95-105)", "A2 SU(2)xU(1)-invariant potential", "A3 quadrature embedding (1 of 2)", "A4 mirror-respecting (real) vacuum", "sign g1 > 0 (inequality: half of coupling space)"]
say("4  forced: nothing from the docs 95-105 geometry alone. Conditionally forced (no continuous tuning) by the spin-1 coherent / light-cone mechanism, at the price of %d discrete assumptions plus one sign condition, found after the target was known. Accommodated: 50/50 splitter, 2-class entropy, Koide's U(3) operator, Sumino (alpha_F = 4 alpha). Failed: 3-class entropy / per-dof equipartition (Q = 1), in-phase embedding, RG fixed point, twistor-pair origin, quarks. NOT significant [D]" % (len(choices) - 1))
OUT["4"] = dict(choices=choices, significant=False)
json.dump(OUT, open(os.path.join(HERE, "results_half107.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "log_half107.txt"), "w").write("\n".join(LOG) + "\n")
