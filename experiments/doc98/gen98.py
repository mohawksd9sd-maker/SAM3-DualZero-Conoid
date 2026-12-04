"""Doc 98: why three generations?  Survey computations (motivation and questions: Shawn Dykes).
A anomaly / Witten / asymptotic-freedom / CP bounds in the SM (any N allowed per generation)
B charge quantisation: p, n, e charges +1, 0, -1 from anomaly cancellation for any odd N_c
C 3-3-1: anomaly cancellation forces N_gen = multiple of N_c; QCD asymptotic freedom then forces N_gen = 3; Landau pole
D index counts on CP^1, CP^2, CP^3 (twistor space): which natural line bundles give 3 zero modes
E octonions: J_n(O) is a Jordan algebra only for n <= 3 (Jordan identity checked numerically); D4 triality
F Koide relation with PDG 2024 lepton masses"""
import json, math, os, itertools
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(98)
LOG = []; OUT = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------------- A. SM bounds
F = sp.Rational
gen = [  # left-handed Weyl fields: (name, N_colour dim, SU(2) dim, Y)   (Q = T3 + Y)
    ("Q", 3, 2, F(1, 6)), ("u^c", 3, 1, F(-2, 3)), ("d^c", 3, 1, F(1, 3)), ("L", 1, 2, F(-1, 2)), ("e^c", 1, 1, F(1))]
def anomalies(fields):
    T3 = lambda n: F(1, 2) if n == 3 else 0     # index of fundamental (antifundamental same sign handled via sign in A3)
    a = {}
    a["SU3^3"] = sum((1 if nm in ("Q",) else -1) * d2 for nm, c, d2, y in fields if c == 3)   # 3 vs 3bar count (weighted by SU2 dim)
    a["SU3^2 Y"] = sum(F(1, 2) * d2 * y for nm, c, d2, y in fields if c == 3)
    a["SU2^2 Y"] = sum(F(1, 2) * c * y for nm, c, d2, y in fields if d2 == 2)
    a["Y^3"] = sum(c * d2 * y ** 3 for nm, c, d2, y in fields)
    a["grav Y"] = sum(c * d2 * y for nm, c, d2, y in fields)
    a["Witten SU2 doublets"] = sum(c for nm, c, d2, y in fields if d2 == 2)
    return a
an = anomalies(gen)
say("A  per-generation anomalies (SM):", {k: str(v) for k, v in an.items()}, "-> all cancel within ONE generation; any N_gen allowed; doublets per generation = 4 (even) -> Witten anomaly absent for any N")
b3 = lambda N: 11 - F(4, 3) * N
b2 = lambda N: F(22, 3) - F(4, 3) * N - F(1, 6)
Nmax3 = max(N for N in range(0, 30) if b3(N) > 0); Nmax2 = max(N for N in range(0, 30) if b2(N) > 0)
cpph = {N: (N - 1) * (N - 2) // 2 for N in range(1, 6)}
say("A  QCD asymptotic freedom: N_gen <= %d ; SU(2) asymptotic freedom (1 Higgs): N_gen <= %d ; CKM CP phases (N-1)(N-2)/2 = %s -> N >= 3 for CP violation" % (Nmax3, Nmax2, cpph))
say("A  measurement, not derivation: LEP Z width N_nu = 2.9963 +- 0.0074 [I: Janot-Jadach 2020]")
OUT["A"] = dict(anom={k: float(v) for k, v in an.items()}, Nmax_QCD_AF=Nmax3, Nmax_SU2_AF=Nmax2, cp_phases=cpph)

# ---------------- B. charge quantisation for general N_c (no nu_R): p, n, e
Nc = sp.symbols("N_c", positive=True)
YQ, Yu, Yd, YL = sp.symbols("Y_Q Y_u Y_d Y_L"); Ye = 1
eqs = [2 * YQ + Yu + Yd, Nc * YQ + YL, 2 * Nc * YQ + Nc * Yu + Nc * Yd + 2 * YL + Ye, 2 * Nc * YQ ** 3 + Nc * Yu ** 3 + Nc * Yd ** 3 + 2 * YL ** 3 + Ye ** 3]
sols = sp.solve(eqs, [YQ, Yu, Yd, YL], dict=True)
chg = {}
for s in sols:
    qu = sp.simplify(F(1, 2) + s[YQ]); qd = sp.simplify(-F(1, 2) + s[YQ]); qe = sp.simplify(-F(1, 2) + s[YL])
    if sp.simplify(qu - qd - 1) == 0 and not sp.simplify(s[Yu] + qu) != 0:   # u^c carries -Q_u (realistic branch)
        pass
    chg[str(s)] = (qu, qd, qe)
real = None
for s in sols:
    qu = sp.simplify(F(1, 2) + s[YQ]); qd = sp.simplify(-F(1, 2) + s[YQ]); qe = sp.simplify(-F(1, 2) + s[YL])
    if sp.simplify(s[Yu] + qu) == 0 and sp.simplify(s[Yd] + qd) == 0:
        real = (qu, qd, qe)
qu, qd, qe = real
rows = {}
for n in (3, 5, 7):
    u, d, e = [float(x.subs(Nc, n)) for x in (qu, qd, qe)]
    p = (n + 1) / 2 * u + (n - 1) / 2 * d; nn = (n - 1) / 2 * u + (n + 1) / 2 * d
    rows[n] = dict(Qu=u, Qd=d, Qe=e, Qp=p, Qn=nn)
say("B  anomaly solution: Q_u = %s, Q_d = %s, Q_e = %s" % (sp.simplify(qu), sp.simplify(qd), sp.simplify(qe)))
for n, r in rows.items():
    say("B  N_c = %d: Q_u=%.4f Q_d=%.4f -> proton %.4f, neutron %.4f, electron %.4f (atoms neutral)" % (n, r["Qu"], r["Qd"], r["Qp"], r["Qn"], r["Qe"]))
OUT["B"] = {str(k): v for k, v in rows.items()}

# ---------------- C. 3-3-1 (beta = -sqrt3, minimal): field content for general assignment and anomaly check
def c331(n_trip_quark_gens, N=3, Nc_=3):
    # left-handed fields: (colour dim, SU3_L: +1 triplet / -1 antitriplet / 0 singlet, X)
    f = []
    for _ in range(N): f.append((1, +1, F(0)))                                       # (nu, e, e^c) ~ (1,3,0)
    nt = n_trip_quark_gens; na = N - nt
    for _ in range(na): f.append((Nc_, -1, F(-1, 3)))                                 # (d, -u, J) ~ (3, 3bar, -1/3), Q_J = -4/3
    for _ in range(nt): f.append((Nc_, +1, F(2, 3)))                                  # (u, d, T) ~ (3, 3, 2/3), Q_T = 5/3
    for _ in range(N): f += [(Nc_, 0, F(-2, 3)), (Nc_, 0, F(1, 3))]                  # u^c, d^c (colour 3bar; sign handled below)
    for _ in range(na): f.append((Nc_, 0, F(4, 3)))                                   # J^c
    for _ in range(nt): f.append((Nc_, 0, F(-5, 3)))                                  # T^c
    return f
def anom331(f, Nc_=3):
    nonsing = [x for x in f if x[1] != 0]
    a = {}
    a["SU3_L^3"] = sum(c * s for c, s, X in nonsing)
    a["SU3_L^2 X"] = sum(F(1, 2) * c * X for c, s, X in nonsing)
    a["SU3_c^2 X"] = sum(F(1, 2) * (3 if s != 0 else 1) * X for c, s, X in f if c == Nc_)
    a["X^3"] = sum(c * (3 if s != 0 else 1) * X ** 3 for c, s, X in f)
    a["grav X"] = sum(c * (3 if s != 0 else 1) * X for c, s, X in f)
    return a
res331 = {}
for N in range(1, 10):
    for nt in range(0, N + 1):
        a = anom331(c331(nt, N))
        if all(v == 0 for v in a.values()):
            res331.setdefault(N, []).append(nt)
say("C  3-3-1 anomaly-free (all five anomalies) for (N_gen: quark-triplet generations): %s" % res331)
af331 = {N: 11 - F(2, 3) * 3 * N for N in range(1, 10)}
allowed = [N for N in res331 if af331[N] > 0]
say("C  QCD AF with 3 quark flavours per generation (u, d, exotic): b3 = 11 - 2 N_gen > 0 -> N_gen <= 5 ; anomaly-free AND AF: N_gen in %s" % allowed)
# general N_c: SU(3)_L cubic: N + Nc nt = Nc (N - nt)  ->  N (Nc - 1) = 2 Nc nt
gen_nc = {nc: [N for N in range(1, 20) if (N * (nc - 1)) % (2 * nc) == 0 and N * (nc - 1) // (2 * nc) <= N] for nc in (3, 5)}
say("C  SU(3)_L cubic anomaly for general N_c: N_gen (N_c - 1) = 2 N_c n_t -> allowed N_gen (<20): %s" % gen_nc)
lep = np.array([[0.5, 1 / (2 * math.sqrt(3))], [-0.5, 1 / (2 * math.sqrt(3))], [0, -1 / math.sqrt(3)]])
Qlep = lep[:, 0] - math.sqrt(3) * lep[:, 1]
say("C  lepton triplet charges Q = T3 - sqrt3 T8 = %s : (nu, e-, e+) = the +/-/0 triple" % np.round(Qlep, 10).tolist())
# Landau pole: g_X diverges where sin^2 theta_W(mu) = 1/4 ; SM one-loop running from M_Z
aY0 = 1 / 127.951 / (1 - 0.23122); a20 = 1 / 127.951 / 0.23122
def s2(t): iY = 1 / aY0 - 41 / 6 / (2 * math.pi) * t; i2 = 1 / a20 + 19 / 6 / (2 * math.pi) * t; return i2 / (i2 + iY)
from scipy.optimize import brentq
tL = brentq(lambda t: s2(t) - 0.25, 0, 20); muL = 91.1876 * math.exp(tL)
say("C  sin^2 theta_W(mu) = 1/4 (Landau pole of g_X, minimal 3-3-1) at mu = %.2f TeV (SM one-loop running) ; literature 3.6-3.9 TeV with 3-3-1 thresholds [R: Morisi-Ricciardi-Perdona PRD 2025], up to 8.5 TeV in a matched EFT [R: arXiv:2305.05066]" % (muL / 1e3))
say("C  data: bilepton m_Y > 1.3 TeV [R: PRD 109 (2024) 055030, ATLAS recast] -> mu_331 >~ 3.85 TeV: minimal model squeezed to 3.85-3.91 TeV (two-Higgs case), one-Higgs case excluded [R]")
OUT["C"] = dict(anomaly_free=res331, allowed=allowed, general_Nc=gen_nc, lepton_charges=Qlep.tolist(), landau_TeV=muL / 1e3)

# ---------------- D. index counts
from math import comb
def chi_CPn(n, m): return comb(m + n, n) if m >= 0 else ((-1) ** n * comb(-m - 1, n) if -m - 1 >= n else 0)
def monomials(nv, deg): return sum(1 for c in itertools.product(range(deg + 1), repeat=nv) if sum(c) == deg)
chk = all(chi_CPn(n, m) == monomials(n + 1, m) for n in (1, 2, 3) for m in range(0, 6))
hits = {n: [m for m in range(-12, 12) if chi_CPn(n, m) == 3] for n in (1, 2, 3)}
dirac_CP3 = {k: chi_CPn(3, k - 2) for k in range(-6, 8)}   # Dirac on spin CP^3 twisted by O(k): index = chi(O(k-2))  (K^{1/2} = O(-2))
say("D  holomorphic Euler characteristic chi(CP^n, O(m)) (checked against monomial counts: %s); chi = 3 occurs for: CP^1 m=%s (O(2) = T CP^1), CP^2 m=%s (O(1)), CP^3 m=%s" % (chk, hits[1], hits[2], hits[3]))
say("D  Dirac on twistor space CP^3 twisted by O(k): index = %s -> never 3" % dirac_CP3)
OUT["D"] = dict(check=chk, hits=hits, dirac_CP3=dirac_CP3)

# ---------------- E. octonions and J_n(O)
def cd_mult(a, b):   # Cayley-Dickson on arrays of length 2^k
    n = len(a)
    if n == 1: return a * b
    h = n // 2; a1, a2, b1, b2 = a[:h], a[h:], b[:h], b[h:]
    conj = lambda x: np.concatenate([x[:1], -x[1:]])
    return np.concatenate([cd_mult(a1, b1) - cd_mult(conj(b2), a2), cd_mult(b2, a1) + cd_mult(a2, conj(b1))])
oconj = lambda x: np.concatenate([x[:1], -x[1:]])
x, y = rng.normal(size=8), rng.normal(size=8)
alt = np.linalg.norm(cd_mult(cd_mult(x, x), y) - cd_mult(x, cd_mult(x, y)))
assoc = np.linalg.norm(cd_mult(cd_mult(x, y), rng.normal(size=8) * 0 + y) - cd_mult(x, cd_mult(y, y)))
z = rng.normal(size=8); nonassoc = np.linalg.norm(cd_mult(cd_mult(x, y), z) - cd_mult(x, cd_mult(y, z)))
normmult = abs(np.linalg.norm(cd_mult(x, y)) - np.linalg.norm(x) * np.linalg.norm(y))
say("E  octonions: alternativity |(xx)y - x(xy)| = %.1e ; composition |xy|-|x||y| = %.1e ; non-associativity |(xy)z - x(yz)| = %.2f" % (alt, normmult, nonassoc))
def herm(n):
    M = np.zeros((n, n, 8))
    for i in range(n):
        M[i, i, 0] = rng.normal()
        for j in range(i + 1, n):
            v = rng.normal(size=8); M[i, j] = v; M[j, i] = oconj(v)
    return M
def mm(A, B):
    n = A.shape[0]; C = np.zeros_like(A)
    for i in range(n):
        for j in range(n):
            for k in range(n): C[i, j] += cd_mult(A[i, k], B[k, j])
    return C
def jp(A, B): return (mm(A, B) + mm(B, A)) / 2
jordan = {}
for n in (2, 3, 4):
    viol = []
    for _ in range(5):
        A, B = herm(n), herm(n); A2 = jp(A, A)
        viol.append(np.linalg.norm(jp(jp(A, B), A2) - jp(A, jp(B, A2))))
    jordan[n] = max(viol)
say("E  Jordan identity (A o B) o A^2 = A o (B o A^2) for Hermitian octonionic n x n: max violation n=2: %.1e, n=3: %.1e, n=4: %.2f -> J_n(O) is Jordan only for n <= 3 (J_3(O): dim %d = 3 + 3x8)" % (jordan[2], jordan[3], jordan[4], 3 + 3 * 8))
# D4 triality: Dynkin automorphisms of simple Lie algebras
def dynkin_auts(cartan):
    n = len(cartan); cnt = 0
    for p in itertools.permutations(range(n)):
        if all(cartan[p[i]][p[j]] == cartan[i][j] for i in range(n) for j in range(n)): cnt += 1
    return cnt
def cartanA(n): return [[2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(n)] for i in range(n)]
def cartanD(n):
    C = cartanA(n); C[n - 1][n - 2] = C[n - 2][n - 1] = 0; C[n - 1][n - 3] = C[n - 3][n - 1] = -1; return C
auts = {"A2": dynkin_auts(cartanA(2)), "A3": dynkin_auts(cartanA(3)), "D4": dynkin_auts(cartanD(4)), "D5": dynkin_auts(cartanD(5)), "D6": dynkin_auts(cartanD(6))}
say("E  Dynkin-diagram automorphism groups: %s -> only D4 = so(8) has S3 (order 6): triality permutes (8_v, 8_s, 8_c); the Z2 that swaps 8_s <-> 8_c (chirality +/-) fixes 8_v" % auts)
OUT["E"] = dict(alt=alt, nonassoc=nonassoc, jordan={str(k): v for k, v in jordan.items()}, dynkin_auts=auts)

# ---------------- F. Koide
me, mmu, mtau = 0.51099895000, 105.6583755, 1776.93          # MeV [I: PDG 2024]
dme, dmmu, dmtau = 1.5e-10, 2.3e-6, 0.09
def Q(a, b, c): return (a + b + c) / (math.sqrt(a) + math.sqrt(b) + math.sqrt(c)) ** 2
q = Q(me, mmu, mtau); h = 1e-4
dq = math.sqrt(sum(((Q(*[m + (h if i == j else 0) for j, m in enumerate((me, mmu, mtau))]) - q) / h * dm) ** 2 for i, dm in enumerate((dme, dmmu, dmtau))))
mtau_pred = brentq(lambda mt: Q(me, mmu, mt) - 2 / 3, 1700, 1850)
r = np.sqrt([me, mmu, mtau]); mu0 = r.mean()
cosd = (r / mu0 - 1) / math.sqrt(2)
delta = math.acos(cosd[2])   # Brannen: sqrt(m_k) = mu (1 + sqrt2 cos(delta + 2 pi k/3)), tau as k = 0
cons = [math.cos(delta + 2 * math.pi * k / 3) for k in (0, 1, 2)]
say("F  Brannen phase delta = %.6f rad vs 2/9 = %.6f (diff %.1e); cos(delta + 2pi k/3) = %s vs fitted %s" % (delta, 2 / 9, delta - 2 / 9, np.round(sorted(cons), 6).tolist(), np.round(sorted(cosd), 6).tolist()))
say("F  Koide Q = %.7f +- %.7f ; Q - 2/3 = %.2e (%.2f sigma) ; Koide-predicted m_tau = %.3f MeV vs PDG %.2f +- %.2f (%.2f sigma)" % (q, dq, q - 2 / 3, (q - 2 / 3) / dq, mtau_pred, mtau, dmtau, (mtau - mtau_pred) / dmtau))
quarks = {"(u,c,t) MSbar@M_Z": (1.27e-3, 0.619, 171.7), "(d,s,b) MSbar@M_Z": (2.9e-3, 0.055, 2.89)}   # [R: Xing-Zhang-Zhou 2012]
qq = {k: Q(*v) for k, v in quarks.items()}
say("F  quark triples: %s (Koide 2/3 fails)" % {k: round(v, 4) for k, v in qq.items()})
OUT["F"] = dict(delta=delta, Q=q, dQ=dq, pull=(q - 2 / 3) / dq, mtau_pred=mtau_pred, quarks=qq)
json.dump(OUT, open(os.path.join(HERE, "results_gen98.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "log_gen98.txt"), "w").write("\n".join(LOG) + "\n")
