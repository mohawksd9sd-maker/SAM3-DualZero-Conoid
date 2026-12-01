"""Doc 77 item 2: can Sen's log coefficient be derived from Dual-Zero ALONE?  Question: Shawn Dykes.
Not inherited from Chandrasekaran (arXiv:2611.34924): every input here is either Dual-Zero (eps(n), w0, Reg2) or stated.

Parts
 A. Regulator theorem, numerically: for -1/2 ln det(D/mu^2) regulated as -1/2 Int dt/t Tr e^{-tD} g(t Lambda^2),
    the ln Lambda coefficient is  zeta_D(0) * [g(inf) - g(0)].  So any UV regulator (Dual-Zero included) gives the SAME
    coefficient zeta_D(0) provided g(inf)=1 (correct low-energy normalisation).  Checked on the exact S^4 scalar
    spectrum (zeta(0) = 29/90 incl. zero mode) with: sharp-ish, Gaussian, Dual-Zero Reg2-paired cutoffs, and a
    'no absolute zero' IR normalisation g(inf) = 1 + w0*eps-type shift (shows the coefficient just rescales).
 B. What Sen's coefficient needs (A. Sen, JHEP 04 (2013) 156, arXiv:1205.0971, eq. 1.2):
    C_local = (2 n_S - 26 n_V + 7 n_F - 233/2 n_{3/2} + 424)/90  plus ensemble terms (-N_C, -N_R/2 ... per ln a).
    Inputs: field content (n_S..., graviton 424) and conserved charges/rotations (N_C, N_R).  None is a Dual-Zero output.
 C. Numerology control: can simple rational multiples of Dual-Zero constants hit the Sen targets?  Compare the hit
    rate with that of random constants (look-elsewhere).  A hit at the random rate is not a derivation.
"""
import json, math, os, sys
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "code"))
from dual_zero_constructive import epsilon, OMEGA0  # noqa: E402

# ---------------- A
def s4_spec(lmax):
    l = np.arange(lmax + 1, dtype=float)
    return l * (l + 3), (2 * l + 3) * (l + 1) * (l + 2) / 6.0

def logdet_coeff(gfun, lmax=4000, Lams=(30.0, 60.0)):
    """d/d ln Lambda of  -1/2 sum_n d_n Int_0^inf dt/t e^{-t lam_n} [g(t Lam^2)-g(inf)]  + zero mode treated alike.
    Uses the Mellin form: for g(s) = Int_0^inf e^{-s u} w(u) du style kernels we just do the t-integral numerically
    per eigenvalue with a cheap closed form for each regulator (see kernels below)."""
    lam, d = s4_spec(lmax)
    out = []
    for Lam in Lams:
        tot = 0.0
        for li, di in zip(lam, d):
            tot += di * gfun(li / Lam ** 2)
        out.append(tot)
    # coefficient of ln Lambda in  -1/2 * ( - sum ...) ; we return the slope of the regulated 'zeta(0)' counting sum
    return (out[1] - out[0]) / math.log(Lams[1] / Lams[0])

# The ln Lambda slope of -1/2 ln det equals the Lambda-independent part of  sum_n h(lam_n/Lam^2) with
# h(x) = -1/2 Int dt/t e^{-t x}(g(t)-g(inf)); its Lambda-derivative is  sum_n x h'(x) * (-2) .  Easier and exact:
# d/dlnLam [ -1/2 ln det_reg ] = sum_n G(lam_n / Lam^2),  G(x) = Int_0^inf dt e^{-t x} t g'(t) ... we implement
# the equivalent and standard statement: slope = sum_n d_n F(lam_n/Lam^2) - (power-law terms), F(x) = cutoff weight,
# and the scale-free part of sum_n d_n F(lam_n/Lam^2) is zeta(0)*F(0)-type constant.  Extract it by a fit in Lam.

def const_term(F_w, lmax=6000, Lams=np.geomspace(20, 200, 9)):
    """Fit  S(Lam) = sum_n d_n F_w(lam_n/Lam^2) = c2 Lam^4 + c1 Lam^2 + c0 (+ tiny) ; return c0 (= scale-free part).
    For a Laplacian on S^4 the c0 term equals zeta(0) * F_w(0) exactly (heat-kernel a_2 term)."""
    lam, d = s4_spec(lmax)
    S = np.array([np.sum(d * F_w(lam / L ** 2)) for L in Lams])
    A = np.vstack([Lams ** 4, Lams ** 2, np.ones_like(Lams), Lams ** -2]).T
    c = np.linalg.lstsq(A, S, rcond=None)[0]
    return float(c[2])

def reg2_pair(F_w):
    """Dual-Zero Reg2 'dual averaging': average the cutoff with its +/- partner around the centre, weights from eps(n)."""
    e1, e2 = abs(epsilon(1)), abs(epsilon(2))
    wplus, wminus = e1 / (e1 + e2), e2 / (e1 + e2)
    return lambda x: wplus * F_w(x * (1 + e2)) + wminus * F_w(x * (1 - e2))

def part_A():
    exact = 29 / 90
    regs = {
        "Gaussian e^{-x}": lambda x: np.exp(-x),
        "e^{-x^2}": lambda x: np.exp(-x * x),
        "(1+x)^{-6}": lambda x: (1 + x) ** -6.0,
    }
    out = {}
    for k, f in list(regs.items()):
        out[k] = const_term(f)
        out[k + " + DZ Reg2 pairing"] = const_term(reg2_pair(f))
    # 'no absolute zero' at the IR end: F(0) = 1 + delta instead of 1, delta = |eps(2)|
    dlt = abs(epsilon(2))
    out["Gaussian with F(0)=1+|eps(2)| (IR shifted)"] = const_term(lambda x: (1 + dlt) * np.exp(-x))
    res = {k: dict(c0=v, ratio_to_29_90=v / exact) for k, v in out.items()}
    return res

# ---------------- B
def sen_C_local(nS=0, nV=0, nF=F(0), n32=0):
    return F(1, 90) * (2 * nS - 26 * nV + 7 * F(nF) - F(233, 2) * n32 + 424)

def part_B():
    Cl = sen_C_local()
    return {"C_local pure gravity": str(Cl),
            "per ln A: S_mixed": str(Cl / 2), "S_mc": str((Cl - 1) / 2), "S_singlet": str((Cl - 3) / 2),  # Sen (1.1),(1.5): -N_C, -N_R with N_C=1, N_R=3 (per ln a, D=4)
            "inputs": "field content (n_S, n_V, n_F, n_3/2, graviton 424 from its own a_4) + N_C, N_R (symmetries)"}

# ---------------- C
def dz_constants():
    e = [epsilon(n) for n in range(1, 12)]
    c = {"w0": OMEGA0, "|eps2|": abs(e[1]), "|eps3|": abs(e[2]), "sum eps": sum(e), "sum|eps|": sum(map(abs, e)),
         "eps2/eps1": e[1] / e[0], "sum eps(n)/n": sum(x / (i + 1) for i, x in enumerate(e)),
         "-ln w0": -math.log(OMEGA0), "sum eps^2": sum(x * x for x in e)}
    return c

def hits(consts, targets, tol=2e-3, pmax=12, qmax=12):
    n = 0; found = []
    for name, c in consts.items():
        for p in range(1, pmax + 1):
            for q in range(1, qmax + 1):
                if math.gcd(p, q) != 1: continue
                v = p / q * c
                for tn, t in targets.items():
                    if abs(v - t) / t < tol:
                        n += 1; found.append(f"{p}/{q}*{name} = {v:.5f} ~ {tn} {t:.5f}")
    return n, found

def part_C():
    targets = {"212/45": 212 / 45, "106/45": 106 / 45, "167/90": 167 / 90, "77/90": 77 / 90}
    dz = dz_constants()
    n_dz, found = hits(dz, targets)
    rng = np.random.default_rng(77)
    trials = [hits({f"r{i}": x for i, x in enumerate(rng.uniform(0.01, 1.0, len(dz)))}, targets)[0] for _ in range(400)]
    return {"n_constants": len(dz), "hits_DZ": n_dz, "examples": found[:8],
            "random_constants_mean_hits": float(np.mean(trials)), "random_p_ge": float(np.mean(np.array(trials) >= n_dz))}

if __name__ == "__main__":
    out = {"A_regulator_universality_S4_scalar": part_A(), "B_sen_inputs": part_B(), "C_numerology_control": part_C()}
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "results_bh_log.json"), "w"), indent=1)
