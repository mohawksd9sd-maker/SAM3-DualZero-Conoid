"""Doc 106: can the three-zero / S3 / twistor / trinification geometry DERIVE Koide (r) and Brannen's delta = 2/9?
Originator of the question: Shawn Dykes. Labels: [D] derived/computed here, [R] literature, [I] measured input,
[A] assumption, [AN] analogy, [C] conjecture, [E] failure.
Convention used throughout (the brief's form): sqrt(m_k) = A (1 + r cos(delta + 2 pi k / 3)), k = 0 heaviest, 1 lightest, 2 middle.
In this form Koide Q = 2/3 <=> r = sqrt(2) (doc 105 wrote r sqrt2, so its 'r = 1' is this r = sqrt2)."""
import json, math, os
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(106)
TAU = 2 * math.pi
# [I] PDG 2024 pole masses (MeV)
ME, SE = 0.51099895000, 0.00000000015
MMU, SMU = 105.6583755, 0.0000023
MTAU, STAU = 1776.93, 0.09

def fit(m3, signs=(1, 1, 1)):
    """exact (A, r, delta) for three masses given light, middle, heavy; delta reduced to the fundamental domain [0, pi/3]"""
    x = np.array(signs, float) * np.sqrt(np.array(m3, float))
    A = x.mean(); y = x / A - 1                        # = r cos(delta + 2 pi k/3)
    yk = {0: y[2], 1: y[0], 2: y[1]}
    c = sum(yk[k] * math.cos(TAU * k / 3) for k in range(3)) * 2 / 3
    s = -sum(yk[k] * math.sin(TAU * k / 3) for k in range(3)) * 2 / 3
    return dict(A=A, r=math.hypot(c, s), delta=math.atan2(s, c), Q=float(sum(m3) / x.sum() ** 2))
def masses(A, r, d):
    v = [A * (1 + r * math.cos(d + TAU * k / 3)) for k in range(3)]
    return sorted(z * z for z in v), v
def dom(d):
    """delta is defined modulo 2 pi/3 (relabel k) and up to sign (k -> -k with reordering): fundamental domain [0, pi/3]"""
    d = d % (TAU / 3)
    return min(d, TAU / 3 - d)

# ---------------- 0. measured values ----------------
f0 = fit([ME, MMU, MTAU])
ds, rs = [], []
for _ in range(20000):
    g = fit([rng.normal(ME, SE), rng.normal(MMU, SMU), rng.normal(MTAU, STAU)]); ds.append(g["delta"]); rs.append(g["r"])
DEL, SDEL = f0["delta"], float(np.std(ds)); R0, SR = f0["r"], float(np.std(rs))
say("0  check: Q = 1/3 + r^2/6 in the brief's form (numerical defect %.1e) -> Koide Q = 2/3 <=> r = sqrt2 [D]" % abs(f0["Q"] - (1 / 3 + R0 ** 2 / 6)))
say("0  leptons (PDG 2024 pole): r = %.6f +- %.6f (sqrt2 = %.6f, pull %.2f sigma), delta = %.7f +- %.7f, 2/9 = %.7f, pull %.2f sigma [D/I]"
    % (R0, SR, math.sqrt(2), (R0 - math.sqrt(2)) / SR, DEL, SDEL, 2 / 9, (DEL - 2 / 9) / SDEL))
OUT["0"] = dict(r=R0, sr=SR, delta=DEL, sdelta=SDEL, Q=f0["Q"])

# ---------------- 1. mechanisms for r = sqrt2 ----------------
C = np.roll(np.eye(3), 1, axis=0)                     # Z3 shift
def circ(a, b): return a * np.eye(3) + b * C + np.conj(b) * C @ C
# 1a Z3 circulant sqrt(M): eigenvalues a + 2|b| cos(phi + 2 pi k/3) -> r = 2|b|/a: any r. Koide <=> Frobenius ||aI|| = ||bC + b*C^2||
a = f0["A"]; b = R0 * a / 2 * np.exp(1j * f0["delta"])
Ms = circ(a, b); ev = np.sort(np.linalg.eigvalsh(Ms)) ** 2
n_s, n_d = np.linalg.norm(a * np.eye(3)), np.linalg.norm(Ms - a * np.eye(3))
ang = math.degrees(math.acos(np.sqrt([ME, MMU, MTAU]).sum() / math.sqrt(3) / math.sqrt(ME + MMU + MTAU)))
say("1a Z3-circulant sqrt(M) = aI + bC + b*C^2 reproduces the leptons (mass defect %.1e) for ANY |b|/a; Koide <=> equal Frobenius norms of the singlet and doublet parts: ||singlet|| = %.6f, ||doublet|| = %.6f; equivalently the sqrt(m) vector sits at %.4f deg to (1,1,1) (45 deg = Koide) -> the circulant ACCOMMODATES r, it does not fix it [D]"
    % (np.abs(ev - np.array([ME, MMU, MTAU])).max(), n_s, n_d, ang))
# 1b natural normalisations of the flip/bridge amplitude sqrt(M) = a(I + c (U + U^dag)), U = e^{i phi} C unitary
cands_r = {"c = 1/2 (real part of U)": 1.0, "c = 1/sqrt2 (unit-norm Hermitian part)": math.sqrt(2), "c = 1 (U + U^dag)": 2.0,
           "c = 1/sqrt3": 2 / math.sqrt(3), "c = 1/3": 2 / 3}
qs = {k: 1 / 3 + v ** 2 / 6 for k, v in cands_r.items()}
say("1b flip-amplitude ansatz sqrt(M) = a (I + c (U + U^dag)), U a unitary Z3 shift with phase: r = 2c; Q for natural c: %s -> Koide only for c = 1/sqrt2, one of >= 5 equally natural normalisations: a choice, not a derivation [D/A]"
    % {k: round(v, 4) for k, v in qs.items()})
# 1c 'two fair flips' power split: weights of Z3 characters (|c0|^2, |c1|^2, |c2|^2); Koide <=> singlet power = doublet power
def q_from_power(p0):  # c1 = c2* (real sqrt m): a^2 = p0, 2|b|^2 = 1 - p0
    return 1 / 3 + 2 * (1 - p0) / 2 / (3 * p0) * 1.0
walks = {"n=%d fair flips, P(middle)" % n: math.comb(n, n // 2) / 2 ** n for n in (2, 4, 6)}
walks["equal characters 1/3"] = 1 / 3
say("1c power split: Koide <=> singlet (central zero) carries exactly half the |amplitude|^2 and the +0/-0 doublet the other half [D]; two fair L/R flips give (1/4, 1/2, 1/4) -> Q = %.4f exactly [AN]; but other equally natural splits give %s -> the n = 2 choice and the 'middle = central zero' map are assumptions [A]"
    % (q_from_power(0.5), {k: round(q_from_power(v), 4) for k, v in walks.items()}))
# 1d 'no true zero' / junction: all sqrt(m) >= 0 for every delta <=> r <= 1 -> Q <= 1/2; lightest exactly zero at delta = 2/9 needs r:
r_zero = -1 / min(math.cos(2 / 9 + TAU * k / 3) for k in range(3))
say("1d 'no true zero' (all sqrt m >= 0 for every delta) forces r <= 1, i.e. Q <= 1/2: it EXCLUDES Koide unless the lightest sqrt m may be pushed through zero; a junction (lightest exactly massless) at delta = 2/9 would need r = %.4f (Q = %.4f), not sqrt2 [E]"
    % (r_zero, 1 / 3 + r_zero ** 2 / 6))
# 1e trinification Yukawas: random (3,3bar) bridge matrices -> distribution of Q (r not fixed)
Qr = []
for _ in range(20000):
    Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    sv = np.linalg.svd(Y, compute_uv=False); Qr.append((sv ** 2).sum() / sv.sum() ** 2)
Qr = np.array(Qr); fr = float(np.mean(np.abs(Qr - 2 / 3) < 1e-5))
say("1e SU(3)^3 trinification bridge Yukawa (generic complex 3x3): Q spread %.3f..%.3f, median %.3f, fraction within 1e-5 of 2/3 = %.1e -> the gauge structure leaves r free [D/E]" % (Qr.min(), Qr.max(), np.median(Qr), fr))
OUT["1"] = dict(ns=float(n_s), nd=float(n_d), angle=ang, qs=qs, q_two_flips=q_from_power(0.5), walks={k: q_from_power(v) for k, v in walks.items()}, r_zero=r_zero, Qmin=float(Qr.min()), Qmax=float(Qr.max()), frac=fr)

# ---------------- 2. mechanisms for delta = 2/9 ----------------
def pull(v): return (dom(v) - DEL) / SDEL
cand = {
    "Z3 quotient phase 2 pi k/3": TAU / 3, "Z9 phase 2 pi/9": TAU / 9, "Z9 phase 4 pi/9": 2 * TAU / 9,
    "doc 102 C-field pi/2": math.pi / 2, "half C-field pi/4": math.pi / 4,
    "junction (electron massless) pi/12": math.pi / 12,
    "Riemann sphere: 0-1 geodesic pi/2, half-angle pi/4": math.pi / 4,
    "Berry phase of triangle (0, 1, omega): area/2 = pi/3": math.pi / 3,
    "Berry phase of hemisphere through cube roots of 1 (doc 105)": math.pi,
    "magic angle arccos(1/sqrt3)": math.acos(1 / math.sqrt(3)), "arccos(1/3) (tetrahedral)": math.acos(1 / 3),
    "spin-1/2 Berry phase at magic angle pi(1-1/sqrt3)": math.pi * (1 - 1 / math.sqrt(3)),
    "spin-1/2 Berry phase at arccos(1/3): pi(2/3)": math.pi * 2 / 3,
    "SU(3)/T^2 Weyl chamber angle pi/3": math.pi / 3, "Fano/GL(3,2) phase 2 pi/7": TAU / 7, "2 pi/168": TAU / 168,
    "numerology Q/3 = (2/3)(1/3)": 2 / 9, "numerology 2/N^2 (N=3)": 2 / 9, "numerology (N-1)/N^2": 2 / 9,
}
res2 = {k: dict(value=dom(v), pull=pull(v)) for k, v in cand.items()}
for k, v in res2.items(): say("2  %-58s delta = %.6f  pull %+.1e sigma" % (k, v["value"], v["pull"]))
# general no-go: any finite-group / quantised-flux / rational-Chern-Simons phase is (p/q) pi
best_q = None
for q in range(1, 100000):
    p = round(DEL * q / math.pi)
    if p > 0 and abs(p * math.pi / q - DEL) < 3 * SDEL: best_q = (p, q); break
say("2  no-go: phases from finite groups, quantised fluxes or rational CS levels are (p/q) pi; the smallest q with p pi/q within 3 sigma of delta is q = %d (p = %d): no Z_N with modest N gives delta [D/E]" % (best_q[1], best_q[0]))
# look-elsewhere: grammar of simple numbers in the fundamental domain [0, pi/3]
vals = set()
for p in range(1, 13):
    for q in range(1, 13):
        for v in (p / q, p * math.pi / q, p / (q * math.pi), math.sqrt(p / q), (p / q) ** 2, math.pi / (p * q), p / q ** 2):
            if 0 < v <= math.pi / 3: vals.add(round(v, 12))
for q in range(13, 61):
    for p in range(1, q):
        v = p * math.pi / q
        if v <= math.pi / 3: vals.add(round(v, 12))
vals = np.array(sorted(vals)); dens = len(vals[(vals > 0.15) & (vals < 0.3)]) / 0.15
dev = abs(DEL - 2 / 9)
hits3 = [float(v) for v in vals if abs(v - DEL) < 3 * SDEL]
p_any = 1 - math.exp(-dens * 2 * dev)
say("2  look-elsewhere: %d distinct simple values (p/q, p pi/q, p/(q pi), sqrt(p/q), (p/q)^2, pi/(pq), p/q^2; p,q <= 12; plus p pi/q to q = 60) in [0, pi/3]; local density near 0.22 = %.0f per unit; values within 3 sigma: %s; chance that SOME simple value lies as close as 2/9 does (|dev| = %.2e): p = %.3f (about %.1f sigma) [D]"
    % (len(vals), dens, hits3, dev, p_any, abs(np.sqrt(2) * __import__('scipy').special.erfcinv(p_any))))
# r = sqrt2 coincidence alone (prior: Q anywhere in its generic range)
p_r = 2 * 3 * SR / 1.0
say("2  for comparison, r = sqrt2 at %.1e precision: chance ~ %.1e for r uniform over a unit range [D]" % (SR, p_r))
OUT["2"] = dict(cands=res2, best_q=best_q, nvals=int(len(vals)), dens=dens, hits3=hits3, p_any=p_any)

# ---------------- 3. consequences ----------------
# 3a Koide alone from e, mu -> m_tau
def tau_from_koide(me, mmu):
    se, sm = math.sqrt(me), math.sqrt(mmu)
    # (me + mmu + x^2) = (2/3)(se + sm + x)^2 -> x^2 - 4(se+sm)x + 3(me+mmu) - 2(se+sm)^2 = 0 ... solve exactly
    S = se + sm; aa = 1 - 2 / 3; bb = -4 / 3 * S; cc = me + mmu - 2 / 3 * S * S
    x = (-bb + math.sqrt(bb * bb - 4 * aa * cc)) / (2 * aa); return x * x
mt_k = tau_from_koide(ME, MMU)
mt_ks = np.std([tau_from_koide(rng.normal(ME, SE), rng.normal(MMU, SMU)) for _ in range(5000)])
# 3b r = sqrt2, delta = 2/9, scale from m_e -> m_mu, m_tau
ms, _ = masses(1, math.sqrt(2), 2 / 9); A_e = math.sqrt(ME / ms[0])
pr, _ = masses(A_e, math.sqrt(2), 2 / 9)
mmu_p, mtau_p = pr[1], pr[2]
say("3a Koide (r = sqrt2) from m_e, m_mu: m_tau = %.4f +- %.4f MeV vs PDG %.2f +- %.2f (pull %.2f sigma) [D/I]" % (mt_k, mt_ks, MTAU, STAU, (mt_k - MTAU) / STAU))
say("3b r = sqrt2 AND delta = 2/9 with only m_e: m_mu = %.5f MeV (PDG %.7f, rel. dev %.1e), m_tau = %.3f MeV (pull %.2f sigma) -> m_tau is consistent, but m_mu misses its 2.2e-8 relative error by ~450 sigma: the joint exact relation is excluded at e/mu precision (see 3c) [D/E]"
    % (mmu_p, MMU, (mmu_p - MMU) / MMU, mtau_p, (mtau_p - MTAU) / STAU))
# 3c joint exactness: with r = sqrt2 imposed, delta is fixed by e and mu alone (ultra-precise) -> compare with 2/9
dK = fit([ME, MMU, mt_k])["delta"]
dKs = float(np.std([(lambda a_, b_: fit([a_, b_, tau_from_koide(a_, b_)])["delta"])(rng.normal(ME, SE), rng.normal(MMU, SMU)) for _ in range(3000)]))
ms2, _ = masses(1, math.sqrt(2), 2 / 9); A_mu = math.sqrt(MMU / ms2[1]); pr2, _ = masses(A_mu, math.sqrt(2), 2 / 9)
say("3b' r = sqrt2 AND delta = 2/9 with scale from m_mu: m_e = %.8f MeV (PDG %.11f, rel. dev %.1e = %.0f sigma), m_tau = %.3f MeV" % (pr2[0], ME, (pr2[0] - ME) / ME, (pr2[0] - ME) / SE, pr2[2]))
say("3c with r = sqrt2 imposed, e and mu alone fix delta_K = %.9f +- %.1e; delta_K - 2/9 = %.2e = %.0f sigma(e, mu) -> r = sqrt2 and delta = 2/9 CANNOT both be exact for PDG pole masses; they agree only at the 1e-5 level set by m_tau (Koide's m_tau 1776.969 vs Brannen's 1776.985, both inside 1776.93 +- 0.09). A future m_tau error below ~0.005 MeV would separate them (or neither) [D]"
    % (dK, dKs, dK - 2 / 9, (dK - 2 / 9) / dKs))
OUT["3"] = dict(mt_koide=mt_k, mt_koide_s=float(mt_ks), mmu_pred=mmu_p, mtau_pred=mtau_p, me_pred=pr2[0], dK=dK, dKs=dKs)
# 3d quarks (M_Z running masses, as doc 105) [I]
mZ = dict(mu=1.27e-3, mc=0.619, mt=171.7, md=2.67e-3, ms=53.2e-3, mb=2.85)   # GeV, approx values at M_Z [I]
fu = fit([mZ["mu"], mZ["mc"], mZ["mt"]]); fd = fit([mZ["md"], mZ["ms"], mZ["mb"]])
say("3d quarks at M_Z: up r = %.3f, delta = %.4f; down r = %.3f, delta = %.4f (domain-reduced %.4f, %.4f) -> neither r = sqrt2 nor delta = 2/9: the lepton mechanism, whatever it is, does not carry over unchanged [D/E]"
    % (fu["r"], fu["delta"], fd["r"], fd["delta"], dom(fu["delta"]), dom(fd["delta"])))
# 3e neutrinos: Koide with -sqrt(m1) (doc 105), and the delta it implies; Brannen-style delta_nu = 2/9 + pi/12 tested on the splitting ratio
D21, S21, D31, S31 = 7.42e-5, 0.21e-5, 2.511e-3, 0.027e-3     # eV^2 NuFIT 5.3 NO [I]
def nu_q(m1): m = np.array([m1, math.sqrt(m1 ** 2 + D21), math.sqrt(m1 ** 2 + D31)]); return (m.sum()) / (-math.sqrt(m[0]) + math.sqrt(m[1]) + math.sqrt(m[2])) ** 2 - 2 / 3, m
from scipy.optimize import brentq
m1 = brentq(lambda x: nu_q(x)[0], 1e-6, 2e-3); mnu = nu_q(m1)[1]
fn = fit(list(mnu), signs=(-1, 1, 1))
ratio_meas = D21 / D31
def ratio_pred(d):
    m, _ = masses(1, math.sqrt(2), d); return (m[1] - m[0]) / (m[2] - m[0])
dn_B = 2 / 9 + math.pi / 12
rp = ratio_pred(dn_B); sr_ = ratio_meas * math.hypot(S21 / D21, S31 / D31)
say("3e neutrinos (NO, -sqrt m1): Koide gives m1 = %.3f meV, sum = %.4f eV, and delta_nu = %.5f (domain %.5f); 2/9 + pi/12 = %.5f [D]. Taking r = sqrt2, delta_nu = 2/9 + pi/12 as a prediction: dm21/dm31 = %.5f vs measured %.5f +- %.5f (pull %.1f sigma) -> %s"
    % (m1 * 1e3, mnu.sum(), fn["delta"], dom(fn["delta"]), dn_B, rp, ratio_meas, sr_, (rp - ratio_meas) / sr_,
       "consistent but the pi/12 shift is itself an extra choice [A]" if abs((rp - ratio_meas) / sr_) < 3 else "excluded [E]"))
OUT["3"].update(qu=dict(r=fu["r"], d=fu["delta"]), qd=dict(r=fd["r"], d=fd["delta"]), m1=m1, sum=float(mnu.sum()), dnu=fn["delta"], dnu_dom=dom(fn["delta"]), ratio_pred=rp, ratio_meas=ratio_meas, ratio_s=sr_)

# ---------------- 4. verdict ----------------
forced_r = False; forced_d = False
say("4  forced: nothing. r = sqrt2 is ACCOMMODATED (circulant / equal singlet-doublet power / c = 1/sqrt2 normalisation are restatements with one chosen number); delta = 2/9 is ACCOMMODATED only by numerology (Q/3, 2/N^2); every geometric phase tried FAILS (finite-group, flux, Riemann-sphere, Berry, junction). Moreover r = sqrt2 and delta = 2/9 are mutually inconsistent as EXACT laws at e/mu precision (3c). Significance bar (both forced, no tuned choice, survives look-elsewhere): NOT met [D]")
OUT["4"] = dict(forced_r=forced_r, forced_d=forced_d)
json.dump(OUT, open(os.path.join(HERE, "results_koide106.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_koide106.txt"), "w").write("\n".join(LOG) + "\n")
