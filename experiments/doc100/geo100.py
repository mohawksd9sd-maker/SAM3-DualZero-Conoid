"""Doc 100 (thread B): infer the internal geometry bottom-up from data (question: Shawn Dykes).
1 Chamseddine-Connes: finite algebra M_a(H) + M_2a(C), Hilbert dim per generation 2(2a)^2 -> a=2 fixed by 16 Weyl fermions/generation; KO-dim bookkeeping
2 hypercharges DERIVED from C+H+M3(C) acting on the bimodule + unimodularity; anomaly check; photon massless
3 global structure: the Z6 element acts trivially on all SM fields
4 spectral distances in the finite SM geometry: C-sheet <-> H-sheet distance; colour sector disconnected
5 minimal Kaluza-Klein internal space (Witten 1981): dimension count; CP^2 is not spin; spin^c zero modes on CP^2 x S^2"""
import json, math, os, itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(100)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------- 1
n_of_a = {a: 2 * (2 * a) ** 2 for a in range(1, 5)}
data_n = 2 * 16            # 16 Weyl fermions per generation incl. nu_R [I/A: nu masses suggest nu_R], doubled by the real structure J
pick = [a for a, n in n_of_a.items() if n == data_n]
say("1  M_a(H)+M_2a(C): Hilbert dim per generation 2(2a)^2 = %s ; data (16 Weyl incl. nu_R, x2 for J) = %d -> a = %s: H+H+M4(C) (Pati-Salam), the order-one condition then reduces it to C+H+M3(C) [R: Chamseddine-Connes 2007-08]" % (n_of_a, data_n, pick))
# KO-dimension sign table (eps, eps', eps'') [R: Connes]; total KO-dim of M4 x F must be 2 mod 8 to remove fermion doubling with chiral Majorana-Weyl-type action [R]
ko = {0: (1, 1, 1), 1: (1, -1, None), 2: (-1, 1, -1), 3: (-1, 1, None), 4: (-1, 1, 1), 5: (-1, -1, None), 6: (1, 1, -1), 7: (1, -1, None)}
need = [k for k in range(8) if (4 + k) % 8 == 2]
say("1  KO-dim of the finite space needed so that 4 + k = 2 mod 8: k = %s (signs eps, eps', eps'' = %s): chirality + no doubling + Majorana masses force KO-dim 6 [R/D]" % (need, ko[need[0]]))
OUT["1"] = dict(n_of_a=n_of_a, a=pick, KO=need)

# ---------- 2 hypercharges from the bimodule
th, ph = sp.symbols("theta phi")
# left action: quaternion on left doublets (no phase); lambda on right-handed: u_R,nu_R: +theta ; d_R,e_R: -theta
# right (opposite, via J) action: quarks feel the M3(C) phase -phi, leptons the C phase -theta
fields = {  # name: (left phase, right phase, colour dim, SU2 dim)
    "Q_L": (0, -ph, 3, 2), "u_R": (th, -ph, 3, 1), "d_R": (-th, -ph, 3, 1),
    "L_L": (0, -th, 1, 2), "nu_R": (th, -th, 1, 1), "e_R": (-th, -th, 1, 1)}
tot = {k: v[0] + v[1] for k, v in fields.items()}
unimod = sp.Eq(sum(v[2] * v[3] * tot[k] for k, v in fields.items()), 0)
phsol = sp.solve(unimod, ph)[0]
Yraw = {k: sp.simplify(t.subs(ph, phsol)) for k, t in tot.items()}
norm = sp.Rational(-1, 2) / Yraw["L_L"]
Y = {k: sp.nsimplify(sp.simplify(v * norm)) for k, v in Yraw.items()}
say("2  unimodularity det = 1 on H_F gives phi = %s ; hypercharges (normalised Y(L) = -1/2): %s" % (phsol, Y))
# anomalies with right-handed fields entering with minus sign
def chirsum(f):
    return sum((1 if k.endswith("_L") else -1) * f(k, v) for k, v in fields.items())
an = {"SU3^2Y": chirsum(lambda k, v: (v[3] * Y[k] if v[2] == 3 else 0)),
      "SU2^2Y": chirsum(lambda k, v: (v[2] * Y[k] if v[3] == 2 else 0)),
      "Y^3": chirsum(lambda k, v: v[2] * v[3] * Y[k] ** 3), "grav": chirsum(lambda k, v: v[2] * v[3] * Y[k])}
say("2  anomalies of the derived charges: %s (all zero: unimodularity = anomaly freedom here)" % {k: str(v) for k, v in an.items()})
YH = sp.Rational(1, 2); Qvev = -sp.Rational(1, 2) + YH
say("2  Higgs = connection on the finite space, doublet with Y = 1/2; Q = T3 + Y on its vev = %s -> U(1)em unbroken, photon massless [D]" % Qvev)
OUT["2"] = dict(Y={k: str(v) for k, v in Y.items()}, anomalies={k: str(v) for k, v in an.items()}, Qvev=str(Qvev))

# ---------- 3 Z6
lefts = {"Q_L": (1, 1, sp.Rational(1, 6)), "u^c": (2, 0, sp.Rational(-2, 3)), "d^c": (2, 0, sp.Rational(1, 3)), "L_L": (0, 1, sp.Rational(-1, 2)), "e^c": (0, 0, 1), "nu^c": (0, 0, 0), "H": (0, 1, sp.Rational(1, 2)), "gluon": (0, 0, 0)}
def phase(t3, t2, y, s): return sp.nsimplify(sp.Mod(sp.Rational(t3, 3) * s + sp.Rational(t2, 2) + y, 1))
works = {s: all(phase(*v, s) == 0 for v in lefts.values()) for s in (1, -1)}
say("3  generator (e^{2 pi i s/3} 1_3, -1_2, e^{2 pi i Y}) acts trivially on every SM field for s = %s -> gauge group (SU3xSU2xU1)/Z6 [D]; data cannot yet tell Z6 from smaller quotients (needs monopoles / line operators) [U]" % [s for s, w in works.items() if w])
OUT["3"] = dict(works={str(k): v for k, v in works.items()})

# ---------- 4 spectral distance in the finite geometry (one generation, Yukawa masses in GeV)
m = dict(nu=0.0, e=0.000511, u=0.00216, d=0.00467, top=172.57, bot=4.18)   # [I: PDG 2024 pole/MSbar, scale-level precision enough]
def Dfin(mu_, md_, mnu, me):
    # basis: [nu_L, e_L, nu_R, e_R] + colour copies of [u_L, d_L, u_R, d_R] (x3)
    blocks = [(mnu, me)] + [(mu_, md_)] * 3
    n = 4 * len(blocks); D = np.zeros((n, n), complex)
    for b, (mup, mdn) in enumerate(blocks):
        o = 4 * b; Yk = np.diag([mup, mdn]); D[o:o + 2, o + 2:o + 4] = Yk; D[o + 2:o + 4, o:o + 2] = Yk.conj().T
    return D
def rep_a(lam, q, mcol):
    # lam complex (C), q 2x2 quaternion matrix (H, on left doublets), mcol 3x3 (M3(C), on quark colour, enters via the right action -> acts on all quark states of a colour line)
    lamR = np.diag([lam, np.conj(lam)])
    blocks = []
    blocks.append(np.block([[q, np.zeros((2, 2))], [np.zeros((2, 2)), lamR]]))
    for c in range(3):
        blocks.append(np.block([[q, np.zeros((2, 2))], [np.zeros((2, 2)), lamR]]))
    A = np.zeros((16, 16), complex)
    for b, Bk in enumerate(blocks): A[4 * b:4 * b + 4, 4 * b:4 * b + 4] = Bk
    return A
def quat(x): a, b, c, d = x; return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])
def dist(D):
    def f(x):
        lam = x[0] + 1j * x[1]; q = quat(x[2:6]); A = rep_a(lam, q, None)
        num = abs(x[0] - x[2]); den = np.linalg.norm(D @ A - A @ D, 2)
        return -num / den if den > 1e-14 else 0.0
    best = 0
    for _ in range(8):
        r = minimize(f, rng.normal(size=6), method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000))
        best = max(best, -r.fun)
    return best
D1 = Dfin(m["u"], m["d"], m["nu"], m["e"]); D3 = Dfin(m["top"], m["bot"], m["nu"], m["e"])
dl1 = dist(D1); dl3 = dist(D3)
say("4  distance between the C-sheet and H-sheet states: 1st-generation masses %.4g GeV^-1 (1/max m = %.4g); 3rd-generation quark masses %.4g GeV^-1 (1/m_t = %.4g) -> d = 1/(largest Yukawa mass) [D]" % (dl1, 1 / max(m["u"], m["d"], m["e"]), dl3, 1 / m["top"]))
# colour: M3(C) acts on the colour index, commuting with D_F (gluons massless) -> [D, a_colour] = 0
mc_ = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
Acol = np.zeros((16, 16), complex)
for i in range(3):
    for j in range(3): Acol[4 + 4 * i:8 + 4 * i, 4 + 4 * j:8 + 4 * j] = mc_[i, j] * np.eye(4)
comm_col = np.linalg.norm(D3 @ Acol - Acol @ D3)
say("4  colour algebra: ||[D_F, a_colour]|| = %.1e -> no Lipschitz bound, colour pure states (CP^2) sit at infinite distance from the C/H sheets [D]" % comm_col)
OUT["4"] = dict(d_gen1=dl1, d_gen3=dl3, inv_mt=1 / m["top"], comm_colour=comm_col)

# ---------- 5 minimal KK geometry
maxsub = {"SU(3)": ("U(2)", 4), "SU(2)": ("U(1)", 1), "U(1)": ("1", 0)}    # largest proper closed subgroups [R]
dims = {"SU(3)": 8, "SU(2)": 3, "U(1)": 1}
mind = {g: dims[g] - h[1] for g, h in maxsub.items()}
say("5  minimal homogeneous space per factor: %s -> CP^2 x S^2 x S^1, total %d extra dims -> D = %d (Witten 1981 minimum) [D given subgroup table]" % (mind, sum(mind.values()), 4 + sum(mind.values())))
Qform = sp.Matrix([[1]])   # intersection form of CP^2 on H^2 = Z
say("5  CP^2 intersection form %s: odd -> w2 != 0, CP^2 is NOT spin; fermions need a spin^c U(1) gauge field (a U(1) is forced, not chosen) [D]" % Qform.tolist())
def chiCP2(q): return (q + 1) * (q + 2) // 2
def chiS2(n): return n + 1
zm = {(q, n): chiCP2(q) * n for q in range(0, 3) for n in range(0, 3)}   # Dirac on S^2 with monopole charge n: index n ; spin^c Dirac on CP^2 with twist q: (q+1)(q+2)/2
say("5  chiral zero modes on CP^2 x S^2 (spin^c twist q, monopole n): index = (q+1)(q+2)/2 x n = %s ; 3 at (q,n)=(1,1) but the 3 is an SU(3) triplet (colour-like), not 3 identical families [D/E]" % {str(k): v for k, v in zm.items()})
say("5  Witten (1983): smooth 11D compactifications cannot give chiral fermions [R]; modern fix = singular G2 / F-theory, where N_gen is a flux / intersection integer chosen per model [R]")
OUT["5"] = dict(mind=mind, D=4 + sum(mind.values()), zero_modes={str(k): v for k, v in zm.items()})
json.dump(OUT, open(os.path.join(HERE, "results_geo100.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_geo100.txt"), "w").write("\n".join(LOG) + "\n")
