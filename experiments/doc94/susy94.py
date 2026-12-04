"""Doc 94 part A: can doc 92's route-4 conditions [f_B(0) = 0, Int f_B = Int f_F] follow from a principle?
 A1  Mellin-multiplier theorem: every scale-covariant linear map f_F -> f_B is f_B = M^-1[m(s) M f_F]; the conditions are exactly
     m(0) = 0 and m(1) = 1.  Minimal local solution m(s) = s: f_B = -x f_F'(x) = (1/2) Lambda d/dLambda f_F(D^2/Lambda^2)
     (the dilatation generator).  Doc 92's example f_B = (2u - u^2/2) e^-u is m(s) = s(3 - s)/2 (also kills Lambda^4).
 A2  exact-spectrum check on S^4: the Lambda^0 (a4) term of Tr f_B(Delta/Lambda^2) vanishes; Lambda d/dLambda identity.
 A3  what the standard structures give: (a) one cutoff on a super-Dirac operator Q (isospectral pairing) -> McKean-Singer:
     Str f(Q^2) = f(0) index, every heat-kernel term cancels incl. gravity (checked on the monopole S^2); (b) one cutoff on
     the physical pair (Delta_B, D_F^2) -> m(s) = 1 (route 3); (c) fermionic action <J psi, D psi> integrated out ->
     -1/2 log det D^2: its scale derivative is zeta(0) = a4 != 0 (route-3-type, with log Lambda); none gives m(0) = 0.
 A4  gauge kinetic coefficients under route 4: bosonic a4 off -> only the fermion trace: positive (sign problem gone) but
     MSSM fermion content gives (4.4, 6, 6) -> not unified.
Framework / questions: Shawn Dykes."""
import json, math, os
import numpy as np
np.seterr(over='ignore')
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

FF = {"exp": (lambda u: np.exp(-u), lambda u: -np.exp(-u)),
      "gauss": (lambda u: np.exp(-u * u), lambda u: -2 * u * np.exp(-u * u)),
      "bump3": (lambda u: np.where(u < 1, (1 - u) ** 3, 0.0), lambda u: np.where(u < 1, -3 * (1 - u) ** 2, 0.0)),
      "smooth_step": (lambda u: 1 / (1 + np.exp(np.minimum(8 * (u - 1), 700))),
                      lambda u: -8 * np.exp(np.minimum(8 * (u - 1), 700)) / (1 + np.exp(np.minimum(8 * (u - 1), 700))) ** 2)}
def mom(f, k):      # f_k = Int u^{k/2-1} f  (k = 2, 4, 6 ...); k = 0 -> f(0)
    if k == 0:
        return float(f(np.array(0.0)))
    return quad(lambda u: u ** (k / 2 - 1) * float(f(np.array(u))), 0, 60, limit=500)[0]

# ---------------- A1  Mellin multipliers
res = {}
for n, (f, fp) in FF.items():
    fB = lambda u, fp=fp: -u * fp(u)                       # m(s) = s
    r = {k: (mom(f, k), mom(fB, k)) for k in (0, 2, 4, 6)}
    res[n] = {str(k): dict(F=v[0], B=v[1], ratio=(v[1] / v[0] if v[0] else None)) for k, v in r.items()}
    say("A1 %-11s f0: F=%.4f B=%.2e | f2: F=%.5f B=%.5f | f4 ratio B/F=%.4f (m(2)=2) | f6 ratio=%.4f (m(3)=3)" % (
        n, r[0][0], r[0][1], r[2][0], r[2][1], r[4][1] / r[4][0], r[6][1] / r[6][0]))
OUT["A1_dilatation_multiplier"] = res
# doc 92 example = m(s) = s(3-s)/2 applied to e^-u
f = lambda u: np.exp(-u)
xd = lambda g: (lambda u: u * (np.gradient(g(u), u) if np.ndim(u) else 0))
u = np.linspace(0, 40, 400001)
fp = -np.exp(-u); xfp = u * fp; xxfp = u * np.gradient(xfp, u)
fB2 = -1.5 * xfp - 0.5 * xxfp
fB92 = (2 * u - 0.5 * u * u) * np.exp(-u)
OUT["A1_doc92_is_s(3-s)/2"] = float(np.max(abs(fB2 - fB92)))
say("A1 doc 92 f_B = (2u - u^2/2)e^-u equals m(s) = s(3-s)/2 applied to e^-u: max dev %.2e" % OUT["A1_doc92_is_s(3-s)/2"])

# ---------------- A2  S^4 exact spectra (scalar Laplacian, unit radius): l(l+3), deg (2l+3)(l+1)(l+2)/6
l = np.arange(0, 8000, dtype=float); lam = l * (l + 3); deg = (2 * l + 3) * (l + 1) * (l + 2) / 6
a4_S4 = (1 / 6) * (5 * 144 - 2 * 36 + 2 * 24) / 360        # Vol/(16pi^2) (1/360)(5R^2 - 2Ric^2 + 2Riem^2), R = 12
def tr(g, L):
    return float(np.sum(deg * g(lam / L ** 2)))
rows = {}
for n, (f, fp) in FF.items():
    if n == "bump3":          # C^1 only: the asymptotic heat-kernel expansion needs a smooth cutoff (kink -> oscillating remainder)
        continue
    fB = lambda x, fp=fp: -x * fp(x)
    L = 40.0
    m4F, m2F, m0F = mom(f, 4), mom(f, 2), mom(f, 0)
    m4B, m2B = mom(fB, 4), mom(fB, 2)
    constF = tr(f, L) - m4F * L ** 4 / 6 - m2F * L ** 2 * 2 / 6
    constB = tr(fB, L) - m4B * L ** 4 / 6 - m2B * L ** 2 * 2 / 6
    h = 1e-4
    dil = (tr(f, L * (1 + h)) - tr(f, L * (1 - h))) / (2 * h)       # Lambda d/dLambda
    rows[n] = dict(const_F=constF, const_F_expected=m0F * a4_S4, const_B=constB, dilatation=dil, two_tr_fB=2 * tr(fB, L))
    say("A2 S^4 %-6s a4 term: fermion-type %.5f (f0 a4 = %.5f), boson f_B: %.2e ; Lambda dS/dLambda = %.6g vs 2 Tr f_B = %.6g" % (
        n, constF, m0F * a4_S4, constB, dil, 2 * tr(fB, L)))
OUT["A2_S4"] = dict(a4_scalar_S4=a4_S4, rows=rows)

# ---------------- A3a  McKean-Singer on S^2 with monopole charge n: Dirac eigenvalues lambda^2 = (j+1/2)^2 - q^2, deg 2j+1,
# j = |q|-1/2 (zero modes, one chirality, 2|q| = |n|), nonzero modes in +- pairs
ms = {}
for n in (0, 1, 2, 5):
    q = n / 2
    js = np.arange(abs(q) + 0.5, abs(q) + 4000.5)
    lam2 = (js + 0.5) ** 2 - q * q; dg = 2 * js + 1
    for fn, g in (("exp", lambda x: np.exp(-x)), ("gauss", lambda x: np.exp(-x * x))):
        L = 50.0
        trp = abs(n) * g(0.0) + np.sum(dg * g(lam2 / L ** 2))      # chirality + : zero modes + nonzero
        trm = np.sum(dg * g(lam2 / L ** 2))                         # chirality - : nonzero only (paired by Q)
        ms["n=%d,%s" % (n, fn)] = dict(Str=float(trp - trm), Tr=float(trp + trm), index_f0=float(abs(n) * g(0.0)))
say("A3a monopole S^2: Str f(Q^2) =", {k: round(v["Str"], 9) for k, v in ms.items()}, "(= f(0) x index; all Lambda^2 terms, incl. gravity, cancel)")
OUT["A3a_mckean_singer"] = ms
# A3c: scale derivative of the fermion determinant on S^4 (scalar-type check): -1/2 log det(Delta/L^2) -> L d/dL = zeta(0) Tr-regularised
# = a4 - (zero modes); with the heat-kernel the constant coefficient is a4_S4 - 1 (the l = 0 zero mode removed)
OUT["A3c_zeta0_S4_scalar"] = a4_S4 - 1.0
say("A3c fermion-determinant route: Lambda d/dLambda(-1/2 log det) ~ zeta(0) = a4 - n_0 = %.4f != 0 (log Lambda gauge terms, route-3 type)" % (a4_S4 - 1.0))

# ---------------- A4  gauge kinetic coefficients from the fermion trace only (route 4): (2/3) sum_Weyl T(R), GUT U(1)
weyl = [("Q", 3, 2, 1 / 6), ("u", 3, 1, -2 / 3), ("d", 3, 1, 1 / 3), ("L", 1, 2, -1 / 2), ("e", 1, 1, 1)] * 3
hino = [("Hu", 1, 2, 1 / 2), ("Hd", 1, 2, -1 / 2)]
def coeff(fields, gauginos):
    b3 = sum(w * 0.5 for _, c, w, y in fields if c == 3); b2 = sum(c * 0.5 for _, c, w, y in fields if w == 2)
    b1 = sum(c * w * y * y for _, c, w, y in fields) * 3 / 5
    if gauginos:
        b3 += 3; b2 += 2
    return [2 / 3 * b for b in (b1, b2, b3)]
sm, mssm = coeff(weyl, False), coeff(weyl + hino, True)
say("A4 F^2 coefficients from the fermion trace: SM fermions %s (unified), MSSM fermions %s (positive, NOT unified)" % (
    [round(x, 3) for x in sm], [round(x, 3) for x in mssm]))
OUT["A4_gauge"] = dict(sm=sm, mssm=mssm)
json.dump(OUT, open(os.path.join(HERE, "results_susy94.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_susy94.txt"), "w").write("\n".join(LOG) + "\n")
