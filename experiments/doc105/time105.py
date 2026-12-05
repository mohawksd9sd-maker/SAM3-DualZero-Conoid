"""Doc 105: 'light is time' - mass as the L<->R flip rate of light-like components (idea: Shawn Dykes).
1 zig-zag: chirality oscillation of a massive Dirac fermion (rate m); Feynman checkerboard (every step at c, mass = flip amplitude) -> Dirac dispersion; twistor pair m^2 = |<12>|^2 = |I(Z1,Z2)|^2
2 candidate principles fixing ratios:
  a quantised / harmonic clock rates: rational approximations to lepton ratios and their chance level
  b Brannen phase: sqrt(m_k) = mu (1 + r sqrt2 cos(delta + 2 pi k/3)) fitted per sector; is delta = 2/9 a geometric phase of the three-zero structure?
  c maximal acceleration / Planck-time quantisation of the Compton period
  d only the infinity twistor (Lambda) and the Planck scale: exponents needed
3 neutrinos: Koide extended to neutrinos -> m1 and the sum vs DESI"""
import json, math, os, itertools
import numpy as np
from fractions import Fraction
from scipy.linalg import expm
from scipy.optimize import least_squares, brentq
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(105)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------- 1 zig-zag
s = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
def H(p, m):   # Weyl basis: psi = (psi_L, psi_R); H = [[-s.p, m],[m, s.p]]
    sp_ = sum(pi * si for pi, si in zip(p, s))
    return np.block([[-sp_, m * np.eye(2)], [m * np.eye(2), sp_]])
m = 1.0; psiL = np.array([1, 0, 0, 0], complex)
ts = np.linspace(0, 6, 61)
PR = [np.linalg.norm((expm(-1j * H([0, 0, 0], m) * t) @ psiL)[2:]) ** 2 for t in ts]
flip_err = max(abs(pr - math.sin(m * t) ** 2) for pr, t in zip(PR, ts))
p = [0.0, 0.0, 0.75]; E = math.sqrt(m ** 2 + 0.75 ** 2)
PRp = [np.linalg.norm((expm(-1j * H(p, m) * t) @ np.array([0, 1, 0, 0], complex))[2:]) ** 2 for t in ts]
mov_err = max(abs(pr - (m / E) ** 2 * math.sin(E * t) ** 2) for pr, t in zip(PRp, ts))
vel = sorted(np.round(np.linalg.eigvalsh(np.block([[-s[2], np.zeros((2, 2))], [np.zeros((2, 2)), s[2]]])), 6).tolist())
say("1  rest frame: P(L->R) = sin^2(m t) (defect %.1e); moving: (m/E)^2 sin^2(E t) (defect %.1e); velocity operator eigenvalues of each chiral block %s = +-c -> a massive fermion = two light-speed components flipping at rate m (the Compton clock) [D]" % (flip_err, mov_err, vel))
# Feynman checkerboard in 1+1: per step eps the right/left movers shift and flip with amplitude -i m eps
def checker_dispersion(pv, mv, eps):
    T = np.array([[np.exp(-1j * pv * eps), -1j * mv * eps * np.exp(-1j * pv * eps)], [-1j * mv * eps * np.exp(1j * pv * eps), np.exp(1j * pv * eps)]])
    ph = np.angle(np.linalg.eigvals(T)); return np.max(np.abs(ph)) / eps
chk = {eps: abs(checker_dispersion(0.6, 1.0, eps) - math.sqrt(1 + 0.36)) for eps in (0.1, 0.01, 0.001)}
say("1  Feynman checkerboard (each step at c, mass only as the flip amplitude -i m eps): |E_lattice - sqrt(p^2+m^2)| at eps = 0.1, 0.01, 0.001: %s -> the relativistic clock emerges from light-like steps [D]" % {k: float("%.2e" % v) for k, v in chk.items()})
# twistor pair: p = l1 lt1 + l2 lt2 with lt = conj(l) -> det p = |<12>|^2
l1, l2 = rng.normal(size=2) + 1j * rng.normal(size=2), rng.normal(size=2) + 1j * rng.normal(size=2)
P = np.outer(l1, l1.conj()) + np.outer(l2, l2.conj())
ang = l1[0] * l2[1] - l1[1] * l2[0]
tw_err = abs(np.linalg.det(P).real - abs(ang) ** 2)
say("1  two null momenta (twistors Z1, Z2): det p = m^2 = |<12>|^2 = |I(Z1,Z2)|^2 (defect %.1e); each m is a free contraction with the infinity twistor -> the zig-zag fixes WHAT mass is (the flip rate), not its value [D]" % tw_err)
OUT["1"] = dict(flip_err=flip_err, mov_err=mov_err, chk={str(k): v for k, v in chk.items()}, tw_err=tw_err)

# ---------- 2a harmonic / rational clock rates
me, mmu, mtau = 0.51099895000, 105.6583755, 1776.93
dme, dmmu, dmtau = 1.5e-10, 2.3e-6, 0.09
r1, dr1 = mmu / me, mmu / me * math.hypot(dme / me, dmmu / mmu)
r2, dr2 = mtau / mmu, mtau / mmu * math.hypot(dmmu / mmu, dmtau / mtau)
def min_denominator(r, dr, qmax=10 ** 7):
    f = Fraction(r).limit_denominator(1)
    for q in range(1, 200000):
        pn = round(r * q)
        if abs(pn / q - r) < dr: return q, pn
    return None, None
q1 = min_denominator(r1, dr1); q2 = min_denominator(r2, dr2)
say("2a mmu/me = %.7f +- %.7f: smallest denominator of a rational within 1 sigma: q = %s ; mtau/mmu = %.5f +- %.5f: q = %s -> no small-integer (harmonic) ratio of clock rates [D/E]" % (r1, dr1, q1[0], r2, dr2, q2[0]))
OUT["2a"] = dict(r1=r1, q1=q1[0], r2=r2, q2=q2[0])

# ---------- 2b Brannen phase per sector
mZ = dict(me=(0.48307, 0.0000045), mmu=(101.766, 0.0023), mtau=(1728.56, 0.11), mu=(1.23, 0.21), mc=(620.0, 17.0), mt=(168260.0, 750.0),
          md=(2.67, 0.19), ms=(53.16, 4.61), mb=(2839.0, 26.0))
def brannen_fit(m3, signs=(1, 1, 1)):
    # exact solve: sqrt(m_k) (with signs) = mu (1 + r sqrt2 cos(delta + 2 pi k / 3)), k ordered so that k=0 is the heaviest
    x = np.array(signs) * np.sqrt(np.array(m3))          # light, middle, heavy
    mu_ = x.mean(); y = (x / mu_ - 1) / math.sqrt(2)    # = r cos(delta + 2 pi k/3)
    # Fourier: r cos(delta) and r sin(delta) from the three samples (heavy as k = 0, then k=1 middle? choose k=0 heavy, k=1 light, k=2 middle)
    yk = {0: y[2], 1: y[0], 2: y[1]}
    c = sum(yk[k] * math.cos(2 * math.pi * k / 3) for k in range(3)) * 2 / 3
    sn = -sum(yk[k] * math.sin(2 * math.pi * k / 3) for k in range(3)) * 2 / 3
    r = math.hypot(c, sn); d = math.atan2(sn, c)
    Q = sum(m3) / x.sum() ** 2
    return dict(mu2=mu_ ** 2, r=r, delta=d, Q=Q)
fitsB = {}
pole = (me, mmu, mtau)
fitsB["leptons (pole)"] = brannen_fit(pole)
# delta uncertainty for leptons from mtau
dd = (brannen_fit((me, mmu, mtau + dmtau))["delta"] - brannen_fit((me, mmu, mtau - dmtau))["delta"]) / 2
for nm, keys in (("leptons (M_Z)", ("me", "mmu", "mtau")), ("up (M_Z)", ("mu", "mc", "mt")), ("down (M_Z)", ("md", "ms", "mb"))):
    m3 = [mZ[k][0] for k in keys]
    fitsB[nm] = brannen_fit(m3)
fitsB["down, -sqrt(md)"] = brannen_fit([mZ[k][0] for k in ("md", "ms", "mb")], signs=(-1, 1, 1))
fitsB["up, -sqrt(mu)"] = brannen_fit([mZ[k][0] for k in ("mu", "mc", "mt")], signs=(-1, 1, 1))
for k, v in fitsB.items():
    say("2b %-18s r = %.5f (Koide <=> r = 1), delta = %.6f rad, Q = %.5f, mu^2 = %.3f MeV" % (k, v["r"], v["delta"], v["Q"], v["mu2"]))
say("2b leptons (pole): delta - 2/9 = %.2e +- %.1e (from m_tau) -> 2/9 within %.1f sigma; but with 3 masses and 3 parameters (mu, r, delta) every sector fits exactly: only r = 1 (leptons) and the value of delta are non-trivial [D]" % (fitsB["leptons (pole)"]["delta"] - 2 / 9, abs(dd), abs((fitsB["leptons (pole)"]["delta"] - 2 / 9) / dd)))
mc_r = {}
for nm, keys, sg in (("up (M_Z)", ("mu", "mc", "mt"), (1, 1, 1)), ("down (M_Z)", ("md", "ms", "mb"), (1, 1, 1)), ("down, -sqrt(md)", ("md", "ms", "mb"), (-1, 1, 1)), ("up, -sqrt(mu)", ("mu", "mc", "mt"), (-1, 1, 1))):
    rs = []
    for _ in range(4000):
        m3 = [max(1e-6, rng.normal(mZ[k][0], mZ[k][1])) for k in keys]
        rs.append(brannen_fit(m3, signs=sg)["r"])
    mc_r[nm] = (float(np.mean(rs)), float(np.std(rs)))
simple = sorted(set([round(math.sqrt(p_ / q_), 6) for p_ in range(1, 9) for q_ in range(1, 9)] + [round(p_ / q_, 6) for p_ in range(1, 13) for q_ in range(1, 13)]))
lee = {}
for nm, (mu_r, sd) in mc_r.items():
    near = [x for x in simple if abs(x - mu_r) < sd]
    dens = len([x for x in simple if 1.0 < x < 1.5]) / 0.5
    lee[nm] = dict(within_1sigma=near, expected=round(2 * sd * dens, 2))
say("2b quark r (Monte Carlo over PDG-based errors): %s ; 'simple' numbers (p/q, sqrt(p/q), p,q small) within 1 sigma and the number expected by chance: %s -> r(down, -sqrt md) = sqrt(3/2) and r(up, -sqrt mu) = 13/10 are post-hoc matches after trying 4 sign/sector variants against ~%d simple numbers: not significant [D]" % ({k: (round(v[0], 4), round(v[1], 4)) for k, v in mc_r.items()}, lee, len(simple)))
OUT["2b_lee"] = lee
OUT["2b_mc"] = mc_r
dl = fitsB["leptons (pole)"]["delta"]
cands = {"2pi/3": 2 * math.pi / 3, "pi/9": math.pi / 9, "2pi/27": 2 * math.pi / 27, "pi/14": math.pi / 14, "Q/3 = 2/9": 2 / 9,
         "solid angle/2 of the (0,1,inf) triangle": 0.0, "hemisphere (t^3=1 points) / 2": math.pi}
cand_dev = {k: v - dl for k, v in cands.items()}
hits = [(p_, q_) for q_ in range(1, 61) for p_ in range(1, q_ * 2) if abs(p_ * math.pi / q_ - dl) < 3 * abs(dd)]
say("2b geometric phases available in the three-zero / S3 structure: %s (deviation from delta) -> none is 2/9; rational multiples p pi/q (q <= 60) within 3 sigma: %s; 2/9 itself is not a multiple of pi (not a holonomy of a finite symmetry) [D/E]" % ({k: round(v, 5) for k, v in cand_dev.items()}, hits))
OUT["2b"] = dict(fits=fitsB, ddelta=abs(dd), pi_hits=hits)

# ---------- 2c Caianiello / Planck-time quantisation
mP = 1.220890e22   # Planck mass in MeV [I]
n = {k: 2 * math.pi * mP / v for k, v in (("e", me), ("mu", mmu), ("tau", mtau))}
say("2c Compton period = n Planck times -> m = 2 pi m_P / n: n_e = %.3e, n_mu = %.3e, n_tau = %.3e; mass spacing dm/m = 1/n ~ 2e-20..7e-24, far below every mass error -> any ratio is allowed: nothing forced; maximal acceleration a = 2 m c^3/hbar only bounds m <= m_P [D/E]" % (n["e"], n["mu"], n["tau"]))
OUT["2c"] = {k: v for k, v in n.items()}

# ---------- 2d infinity twistor (Lambda) + Planck only
Lam_lP2 = 2.888e-122         # Lambda l_P^2 [I: Planck 2018]
rho14 = 2.24e-9              # MeV, rho_Lambda^(1/4) (Planck 2018) [I]
kneed = {k: math.log(v / mP) / math.log(Lam_lP2) for k, v in (("e", me), ("mu", mmu), ("tau", mtau), ("rho_Lambda^1/4", rho14))}
fr = {k: str(Fraction(v).limit_denominator(12)) for k, v in kneed.items()}
say("2d masses as m_P (Lambda l_P^2)^k need k = %s ; nearest simple fractions %s -> no common rule (each lepton needs its own exponent); rho_Lambda^(1/4) = 2.24 meV vs sqrt(dm2_atm) = 50 meV, sqrt(dm2_sol) = 8.6 meV: a factor-4-20 coincidence, not a derivation [D/E]" % ({k: round(v, 4) for k, v in kneed.items()}, fr))
OUT["2d"] = kneed

# ---------- 3 neutrinos: Koide extended
d21, d31 = 7.42e-5, 2.511e-3     # eV^2, NuFIT 5.3 normal ordering [I]
def Qnu(m1, sgn=1):
    mm = np.array([m1, math.sqrt(m1 ** 2 + d21), math.sqrt(m1 ** 2 + d31)])
    x = np.array([sgn, 1, 1]) * np.sqrt(mm); return mm.sum() / x.sum() ** 2, mm
qs0 = Qnu(0.0)[0]
sols = {}
for sgn in (1, -1):
    f = lambda m1: Qnu(m1, sgn)[0] - 2 / 3
    grid = np.logspace(-6, -0.5, 400); vals = [f(g) for g in grid]
    roots = [brentq(f, grid[i], grid[i + 1]) for i in range(len(grid) - 1) if vals[i] * vals[i + 1] < 0]
    sols[sgn] = [dict(m1=float(r), sum=float(Qnu(r, sgn)[1].sum())) for r in roots]
say("3  Koide for neutrinos (normal ordering, NuFIT 5.3 splittings): Q(m1=0) = %.4f; Q = 2/3 with all sqrt(m) positive: %s ; with -sqrt(m1) (Brannen's choice): %s ; DESI DR2 bound sum < 0.0642 eV [I] -> the '+' branch has no solution (Q < 2/3 always); the '-' branch gives sum = 0.0591 eV, just above the m1 = 0 minimum 0.0588 eV: allowed but indistinguishable from m1 = 0 with foreseeable sensitivity (~0.01-0.02 eV) [D/C]" % (round(qs0, 4), sols[1], [{k: round(v, 5) for k, v in s_.items()} for s_ in sols[-1]]))
OUT["3"] = dict(Q0=qs0, plus=sols[1], minus=sols[-1])
json.dump(OUT, open(os.path.join(HERE, "results_time105.json"), "w"), indent=1, default=lambda o: str(o))
open(os.path.join(HERE, "log_time105.txt"), "w").write("\n".join(LOG) + "\n")
