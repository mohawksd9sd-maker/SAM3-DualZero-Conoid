"""Doc 153: periodic K on flux branches (builds on doc 144 A2), the orbifold without the second Z3 (MRZ coupling), and an
N=2-sector threshold toy. Originator: Shawn Dykes. Pre-registration: criteria153.json (committed before this code).
Labels: [D] computed, [R] literature, [A] assumption."""
import itertools, json, math, os, sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import fsolve
HERE = os.path.dirname(os.path.abspath(__file__)); DOC = os.path.basename(HERE).replace("doc", "")
sys.path.insert(0, os.path.join(HERE, "..", "doc128")); sys.path.insert(0, os.path.join(HERE, "..", "doc129"))
import consistent128 as d128
LOG, OUT = [], {}
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(153)

# ======================= Q1: is doc 144's Delta W a flux shift? =======================
t1, t2, t3, N, Phi, L, p, kk = sp.symbols("t1 t2 t3 N Phi L p k")
def basis_dgkt(extra=()):
    # DGKT flux superpotential monomials: e0, e_a t_a, F2 quanta q_a (t_b t_c), m0 t1 t2 t3, p N   (+ optional extra terms)
    return [sp.Integer(1), t1, t2, t3, t2 * t3, t1 * t3, t1 * t2, t1 * t2 * t3, N] + list(extra)
def absorb_symbolic(dW, basis):
    cs = sp.symbols("c0:%d" % len(basis)); expr = sp.expand(dW - sum(c * b for c, b in zip(cs, basis)))
    gens = [t1, t2, t3, N, Phi] + [s for s in expr.free_symbols if str(s).startswith("T")]
    eqs = sp.Poly(expr, *gens).coeffs(); sol = sp.solve(eqs, cs, dict=True)
    return bool(sol)
def absorb_numeric(dW, basis, nsamp=200):
    syms = sorted(set().union(*[b.free_symbols for b in basis]) | dW.free_symbols - {L, p, kk}, key=str)
    f = sp.lambdify(syms, dW.subs({L: 1.3, p: -1, kk: sp.Rational(1, 4)})); fb = [sp.lambdify(syms, b) for b in basis]
    X = rng.normal(size=(nsamp, len(syms))) + 1j * rng.normal(size=(nsamp, len(syms)))
    A = np.array([[complex(g(*x)) * np.ones(1)[0] for g in fb] for x in X]); y = np.array([complex(f(*x)) for x in X])
    c, *_ = np.linalg.lstsq(A, y, rcond=None); return float(np.max(np.abs(A @ c - y)))
dW_full = -2 * p * kk * (2 * Phi * L + t1 * L ** 2); dW_half = -2 * p * kk * (t1 * L ** 2 - 2 * Phi * L)
ctrl1 = absorb_symbolic(5 * t1, basis_dgkt()) and absorb_numeric(5 * t1 + 0 * Phi, basis_dgkt()) < 1e-10
q1 = {}
for name, dW in (("full_period", dW_full), ("half_period_mirror", dW_half)):
    s1 = absorb_symbolic(dW.subs({L: sp.Rational(13, 10), p: -1, kk: sp.Rational(1, 4)}), basis_dgkt()); r2 = absorb_numeric(dW, basis_dgkt())
    q1[name] = dict(absorbed_way1=s1, residual_way2=r2, absorbed_way2=r2 < 1e-10)
say("Q1 doc 144's Delta W in the DGKT flux basis: %s; control C1 (Delta W = 5 t1 is a pure e_1 shift) absorbed both ways: %s. The obstruction is the Phi-linear term -4 p k L Phi, which no DGKT flux multiplies [D]" % (q1, ctrl1))
OUT["Q1"] = q1; OUT["C1"] = bool(ctrl1)

# ======================= Q2: the orbifold without the second Z3 =======================
# real coordinates: torus i occupies (x_{2i}, x_{2i+1}); complex z_i = x_{2i} + i x_{2i+1} in doc 128's hexagonal embedding E
def rot(a): return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
def blk(Ms):
    M = np.zeros((6, 6))
    for i, m in enumerate(Ms): M[2 * i:2 * i + 2, 2 * i:2 * i + 2] = m
    return M
def mixed_forms():
    """real 2-forms Re, Im of dz_i ^ dzbar_j (i != j) and the diagonal i dz_i ^ dzbar_i, as antisymmetric 6x6 matrices."""
    def dz(i):
        v = np.zeros(6, complex); v[2 * i] = 1; v[2 * i + 1] = 1j; return v
    out = {}
    for i in range(3):
        for j in range(3):
            w = np.outer(dz(i), dz(j).conj()); w = w - w.T
            if i == j: out["J%d" % (i + 1)] = (1j * w).real
            elif i < j:
                out["Re_%d%d" % (i + 1, j + 1)] = w.real; out["Im_%d%d" % (i + 1, j + 1)] = w.imag
    return out
FORMS = mixed_forms()
def pull(M, w): return M.T @ w @ M
def parity(M, w):
    w2 = pull(M, w); n = np.sum(w * w)
    if np.allclose(w2, w): return +1
    if np.allclose(w2, -w): return -1
    return 0   # mixes with other forms: decompose below
# BGK Z3 (theta: 120 deg in every torus, doc 128 TH) and Omega R (doc 128 REF, in real coordinates via E)
E = d128.E
def lat_to_real(Mlat): return E @ Mlat @ np.linalg.inv(E)
TH_real = blk([lat_to_real(d128.TH)] * 3); R_real = blk([lat_to_real(m) for m in d128.REF])
# DGKT second Z3 (doc 129 ROT_Q) for control C2
import flux129 as d129
Q_real = blk([rot(a) for a in d129.ROT_Q])
names = list(FORMS)
def invariant_space(Ms):
    """basis of the real span of FORMS invariant under every M in Ms (linear algebra on the 15-dim span)."""
    V = np.array([FORMS[n][np.triu_indices(6, 1)] for n in names]).T          # 15 x 9 (columns = forms)
    cons = []
    for M in Ms:
        P = np.array([pull(M, FORMS[n])[np.triu_indices(6, 1)] for n in names]).T
        cons.append(P - V)
    C = np.vstack(cons); u, s, vt = np.linalg.svd(C); null = vt[np.sum(s > 1e-9):]
    return null   # rows: coefficient vectors over names
inv_bgk = invariant_space([TH_real]); inv_dgkt = invariant_space([TH_real, Q_real])
mixed_idx = [i for i, n in enumerate(names) if not n.startswith("J")]
def mixed_dim(null): return int(np.linalg.matrix_rank(null[:, mixed_idx], tol=1e-9)) if len(null) else 0
# Omega R odd part (J_c moduli)
def odd_part(null):
    if not len(null): return null
    forms = [sum(c * FORMS[n] for c, n in zip(row, names)) for row in null]
    Pm = np.array([[np.sum(pull(R_real, f) * g) / np.sum(g * g) for g in forms] for f in forms])
    ev, evec = np.linalg.eig(Pm.T); odd = [np.real(evec[:, i]) @ null for i in range(len(ev)) if abs(ev[i] + 1) < 1e-8]
    return np.array(odd)
odd_bgk = odd_part(inv_bgk); odd_dgkt = odd_part(inv_dgkt)
# our brane pi_0 in doc 128's lattice: wrapping vectors U0 -> real tangent vectors
U = [E @ np.array(w, float) for w in d128.U0]
def vec6(i, v2):
    v = np.zeros(6); v[2 * i:2 * i + 2] = v2; return v
brane = [vec6(i, U[i]) for i in range(3)]
def m_way1(w):
    """int_Pi omega ^ zeta_j via the antisymmetrised 3-form (omega ^ zeta_j)(u1, u2, u3), zeta_j(u_l) = delta_jl."""
    out = []
    for j in range(3):
        tot = 0.0
        for perm in itertools.permutations(range(3)):
            sgn = np.linalg.det(np.eye(3)[list(perm)]); a, b, c = perm
            tot += sgn * (brane[a] @ w @ brane[b]) * (1.0 if c == j else 0.0)
        out.append(tot / 2.0)
    return out
def m_way2(w_name_coeffs):
    """complex formula: (dz_i ^ dzbar_k)(u_i, u_k) = z(u_i) conj(z(u_k)), with the third torus j carrying zeta_j."""
    zs = [complex(*U[i]) for i in range(3)]; out = []
    for j in range(3):
        i, k = [x for x in range(3) if x != j]; val = 0.0
        for n, c in w_name_coeffs:
            if n.startswith("J"): continue
            a, b = int(n[-2]) - 1, int(n[-1]) - 1
            if {a, b} != {i, k}: continue
            z = zs[a] * zs[b].conjugate(); z = z if (a, b) == (i, k) else -z.conjugate()   # (dz_a dzbar_b)(u_i,u_k) with order
            val += c * (2 * z.real if n.startswith("Re") else 2 * z.imag) / 2
        out.append(val)
    return out
mtab = []
for row in odd_bgk:
    w = sum(c * FORMS[n] for c, n in zip(row, names)); m1 = m_way1(w); m2 = m_way2(list(zip(names, row)))
    mtab.append(dict(form={n: round(float(c), 6) for n, c in zip(names, row) if abs(c) > 1e-9}, m_way1=[round(x, 9) for x in m1], m_way2=[round(x, 9) for x in m2]))
q2_agree = all(np.allclose(r["m_way1"], r["m_way2"], atol=1e-8) for r in mtab)
nonzero_m = any(max(abs(x) for x in r["m_way1"]) > 1e-8 and any(not k.startswith("J") for k in r["form"]) for r in mtab)
C2 = mixed_dim(inv_dgkt) == 0
say("Q2 Z3-invariant real 2-forms: BGK T^6/Z3 (no second Z3) %d (mixed part %d); DGKT T^6/Z3^2 %d (mixed part %d, control C2 = doc 129 C3: %s). Omega R-odd (J_c moduli) in BGK: %d forms [D]" % (len(inv_bgk), mixed_dim(inv_bgk), len(inv_dgkt), mixed_dim(inv_dgkt), C2, len(odd_bgk)))
say("Q2 MRZ coupling m^a_j = int_Pi omega_a ^ zeta_j for our brane pi_0 on each Omega R-odd form (way 1 antisymmetrised / way 2 complex formula): %s; ways agree %s; a mixed form with m != 0 exists: %s [D]" % (mtab, q2_agree, nonzero_m))
# absorbability with the MRZ terms added: W gains Phi * T_a (mixed moduli T_a) and F2 terms T_a T_b
Ts = sp.symbols("T4:10")
extra = [Phi * T for T in Ts] + [a * b for a, b in itertools.combinations_with_replacement((t1, t2, t3) + Ts, 2)] + list(Ts)
q2abs = {}
for name, dW in (("full_period", dW_full), ("half_period_mirror", dW_half)):
    s1 = absorb_symbolic(dW.subs({L: sp.Rational(13, 10), p: -1, kk: sp.Rational(1, 4)}), basis_dgkt(extra)); r2 = absorb_numeric(dW, basis_dgkt(extra))
    q2abs[name] = dict(absorbed_way1=s1, residual_way2=r2)
say("Q2 with the MRZ bilinears Phi T_a and the mixed F2 terms added to the flux basis, Delta W absorbed: %s. Within MRZ's own analysis the bilinear fixes Phi = 0 (eq. 3.8-3.9) [R] -> the endpoint again; a full vacuum search with mixed moduli is a new model build: PARKED for a later round [D/R]" % q2abs)
OUT["Q2"] = dict(n_inv_bgk=len(inv_bgk), mixed_bgk=mixed_dim(inv_bgk), n_inv_dgkt=len(inv_dgkt), mixed_dgkt=mixed_dim(inv_dgkt), n_odd_bgk=len(odd_bgk), m_table=mtab, agree=q2_agree, mrz_coupling_nonzero=nonzero_m, absorb=q2abs); OUT["C2"] = bool(C2)

# ======================= Q3: N=2-sector threshold toy =======================
mp.mp.dps = 30
def lognorm(x, y, U):
    Y = mp.mpc(x, y); q = mp.exp(1j * mp.pi * U)
    return float(mp.log(abs(mp.jtheta(1, mp.pi * Y, q))) - mp.pi * y ** 2 / mp.im(U))
def grad(x, y, U, h=1e-6): return np.array([(lognorm(x + h, y, U) - lognorm(x - h, y, U)) / (2 * h), (lognorm(x, y + h, U) - lognorm(x, y - h, U)) / (2 * h)])
def hess(x, y, U, h=1e-4):
    f = lambda a, b: lognorm(a, b, U); H = np.zeros((2, 2))
    H[0, 0] = (f(x + h, y) - 2 * f(x, y) + f(x - h, y)) / h ** 2; H[1, 1] = (f(x, y + h) - 2 * f(x, y) + f(x, y - h)) / h ** 2
    H[0, 1] = H[1, 0] = (f(x + h, y + h) - f(x + h, y - h) - f(x - h, y + h) + f(x - h, y - h)) / (4 * h * h); return H
def reduce(x, y, U):
    Ur, Ui = float(mp.re(U)), float(mp.im(U)); b = y / Ui; a = x - b * Ur; a, b = a % 1, b % 1
    return round(a, 5) % 1, round(b, 5) % 1   # lattice coordinates (a, b): Y = a + b U
q3 = {}
for lab, U in (("hexagonal", mp.exp(1j * mp.pi / 3)), ("square", mp.mpc(0, 1))):
    Ur, Ui = float(mp.re(U)), float(mp.im(U))
    per = max(abs(lognorm(0.31 + 1, 0.17, U) - lognorm(0.31, 0.17, U)), abs(lognorm(0.31 + Ur, 0.17 + Ui, U) - lognorm(0.31, 0.17, U)))
    found = {}
    for a0 in np.linspace(0.025, 0.975, 20):
        for b0 in np.linspace(0.025, 0.975, 20):
            x0, y0 = a0 + b0 * Ur, b0 * Ui
            sol, info, ier, _ = fsolve(lambda z: grad(z[0], z[1], U), [x0, y0], full_output=True)
            if ier == 1 and np.max(np.abs(grad(sol[0], sol[1], U))) < 1e-7:
                key = reduce(sol[0], sol[1], U)
                if key in [(0.0, 0.0)]: continue
                if key not in found:
                    ev = np.linalg.eigvalsh(hess(sol[0], sol[1], U)); found[key] = "max" if ev.max() < 0 else ("min" if ev.min() > 0 else "saddle")
    # way 2: symmetric points evaluated directly
    sym = {"half (1/2,0)": (0.5, 0), "half (0,1/2)": (0, 0.5), "half (1/2,1/2)": (0.5, 0.5)}
    if lab == "hexagonal": sym.update({"Z3 (1/3,1/3)": (1 / 3, 1 / 3), "Z3 (2/3,2/3)": (2 / 3, 2 / 3)})
    w2 = {}
    for nm, (a, b) in sym.items():
        x, y = a + b * Ur, b * Ui; g = grad(x, y, U); ev = np.linalg.eigvalsh(hess(x, y, U))
        w2[nm] = dict(grad=float(np.max(np.abs(g))), type="max" if ev.max() < 0 else ("min" if ev.min() > 0 else "saddle"))
    agree = sorted(found) == sorted(reduce(a + b * Ur, b * Ui, U) for a, b in sym.values()) and all(found[reduce(a + b * Ur, b * Ui, U)] == w2[nm]["type"] for nm, (a, b) in sym.items())
    q3[lab] = dict(periodicity=per, zero_at_origin=float(abs(mp.jtheta(1, 0, mp.exp(1j * mp.pi * U)))), way1_critical=dict((str(k), v) for k, v in found.items()), way2_symmetric=w2, agree=bool(agree))
C3 = all(q3[l]["periodicity"] < 1e-10 and q3[l]["zero_at_origin"] < 1e-20 for l in q3)
say("Q3 N=2-sector toy, SUSY critical points D_Y W = 0 <=> critical points of ||theta1(Y|U)|| (lattice coordinates Y = a + bU): %s; control C3 (double periodicity, zero at Y = 0): %s [D within [A] toy]" % (q3, C3))
OUT["Q3"] = q3; OUT["C3"] = bool(C3)

P1 = OUT["C1"] and OUT["C2"] and OUT["C3"]
P2 = all(v["absorbed_way1"] == v["absorbed_way2"] for v in q1.values()) and q2_agree and all(q3[l]["agree"] for l in q3)
v1 = "FOUND" if any(v["absorbed_way1"] for v in q1.values()) else "NOT_FOUND_WITHIN_F%s" % DOC
hexZ3 = [k for k, v in q3["hexagonal"]["way2_symmetric"].items() if k.startswith("Z3") and v["grad"] < 1e-7]
OUT["verdict"] = dict(Q1="half period symmetric on another DGKT flux branch: " + v1,
                      Q2="MRZ coupling nonzero: %s; Delta W absorbable with it: %s; full vacuum search PARKED (new model build)" % (nonzero_m, any(v["absorbed_way1"] for v in q2abs.values())),
                      Q3="toy: SUSY critical points at the half-periods and, on the hexagonal torus, at the Z3 (third-of-period) points %s - FOUND_WITHIN_TOY (assumption-laden, no consistent model)" % hexZ3,
                      P1=P1, P2=P2, significant=False)
say("V  %s" % OUT["verdict"])
json.dump(OUT, open(os.path.join(HERE, "results%s.json" % DOC), "w"), indent=1, default=str)
open(os.path.join(HERE, "log%s.txt" % DOC), "w").write("\n".join(LOG) + "\n")

# ---- supplementary (NOT pre-registered): a rectangular torus like the DGKT-fixed Kahler modulus (b = 0, v = sqrt 5) ----
Ur = mp.mpc(0, math.sqrt(5)); supp = {}
for nm, (a, b) in {"Z3-like (1/3,1/3)": (1 / 3, 1 / 3), "half (1/2,0)": (0.5, 0), "half (0,1/2)": (0, 0.5), "half (1/2,1/2)": (0.5, 0.5)}.items():
    x, y = a, b * math.sqrt(5); supp[nm] = float(np.max(np.abs(grad(x, y, Ur))))
say("S  supplementary (not pre-registered): rectangular open-modulus torus tau = i sqrt5 (as if the relevant modulus sat at the DGKT value b = 0, v = sqrt5): |grad log||theta1|||| at %s -> half-periods critical, the (1/3,1/3) point is not; the Z3 points need the hexagonal shape [D within toy]" % {k: "%.1e" % v for k, v in supp.items()})
OUT["supplementary_rectangular"] = supp
json.dump(OUT, open(os.path.join(HERE, "results%s.json" % DOC), "w"), indent=1, default=str)
open(os.path.join(HERE, "log%s.txt" % DOC), "w").write("\n".join(LOG) + "\n")
