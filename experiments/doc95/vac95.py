"""Doc 95: the Dual-Zero "no true nothing" postulate, the three-zeros (0 ~ infinity) junction, the junction field and its
photon coupling (framework, motivation and questions: Shawn Dykes).  Quantitative checks only; interpretation in the doc.
Units: GeV, M_P-bar = 2.435e18 GeV."""
import json, math, os
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
MPB = 2.435e18; LAM = 7.428191e15; HBARC_M = 1.97327e-16   # GeV m
H0_KMS = 68.36; OM = 0.3009                                 # DESI DR2 + CMB, LCDM [I: arXiv:2503.14738]
H0 = H0_KMS / 299792.458 / 3.0857e22 * 299792458 * 6.58212e-25   # GeV
YR = 3.15576e7 / 6.58212e-25                                    # 1 yr in GeV^-1
out = {}

# ---- P1: vacuum term of the spectral action vs the observed dark energy density
rho_obs = 3 * (1 - OM) * H0 ** 2 * MPB ** 2
coef = 48 / math.pi ** 2                    # CCM: (48 f4 Lambda^4/pi^2) sqrt(g), SM + nu_R, 3 generations [R: Chamseddine-Connes-Marcolli 2007]
rho_std = coef * LAM ** 4                   # f4 = 1
routes = {"standard (m=1, bosons not in D)": rho_std, "route 3 supertrace, n_F = n_B (SUSY)": 0.0, "route 4, m(s)=s: f4(n_F - 2 n_B), n_B = n_F": -rho_std}
say("P1 observed rho_DE = %.3e GeV^4 (H0 = %.2f, Omega_L = %.4f)" % (rho_obs, H0_KMS, 1 - OM))
for k, v in routes.items():
    say("P1 spectral Lambda^4 term, %-40s: %+.3e GeV^4  (ratio to observed %s)" % (k, v, "%.1e" % (v / rho_obs) if v else "0"))
out["P1"] = dict(rho_obs=rho_obs, routes=routes, log10_mismatch=math.log10(rho_std / rho_obs))

# ---- P2: "no empty spectral triple" => at least one Dirac eigenvalue below the cutoff.  S^4 of radius a: |lambda_min| = 2/a.
a_min = 2 / LAM
say("P2 Dirac on S^4: |lambda_min| = 2/a ; spectrum below Lambda non-empty => a >= 2/Lambda = %.3e GeV^-1 = %.3e m (Planck length 1.616e-35 m)" % (a_min, a_min * HBARC_M))
# Weyl count check on S^4: number of Dirac eigenvalues with |lambda| < L is ~ (4/3)*(L a)^4/... compute exactly
def n_dirac(La):
    # S^4 Dirac: |lambda| = n + 2 (n >= 0), multiplicity 2 * 4 * C(n+3, 3)/... use 4*(n+1)(n+2)(n+3)/3 per sign -> total 2x
    n = np.arange(0, int(La) + 2); lam = n + 2; mult = 2 * 4 * (n + 1) * (n + 2) * (n + 3) / 6
    return int(np.sum(mult[lam < La]))
say("P2 exact S^4 Dirac counts below Lambda*a = 1.9, 2.1, 3.1: %d, %d, %d (first modes appear at Lambda*a = 2)" % (n_dirac(1.9), n_dirac(2.1), n_dirac(3.1)))
# Lorentz-violating reading excluded: linear LIV at E_QG = Lambda vs LHAASO E_QG,1 > 1.0e20 GeV [I: PRL 133 (2024) 071501]
out["P2"] = dict(a_min_m=a_min * HBARC_M, LIV_ratio=1.0e20 / LAM, counts=[n_dirac(1.9), n_dirac(2.1), n_dirac(3.1)])
say("P2 if the minimum length meant linear Lorentz violation at E_QG = Lambda: excluded, LHAASO needs E_QG,1 > 1.0e20 GeV = %.0f x Lambda" % (1e20 / LAM))

# ---- P3: three zeros, 0 ~ infinity identified (projective line).  Inversion-symmetric cutoff f(u) = f(1/u).
f = lambda u: math.exp(-u - 1 / u) if u > 0 else 0.0
M = lambda s: quad(lambda u: u ** (s - 1) * f(u), 0, np.inf, limit=200)[0]
say("P3 inversion-symmetric cutoff f(u)=exp(-u-1/u): f(0) = f(inf) = 0 ; Mellin M(s) = M(-s): M(1)=%.6f M(-1)=%.6f, M(2)=%.6f M(-2)=%.6f" % (M(1), M(-1), M(2), M(-2)))
say("P3 => f0 = f(0) = 0: the a4 term (gauge kinetic terms, Higgs kinetic and quartic) vanishes for EVERY f with f(u)=f(1/u) and Tr f finite")
out["P3"] = dict(M1=M(1), Mm1=M(-1), M2=M(2), Mm2=M(-2), f0=0.0)

# ---- P4: parity of the spectral action: no F Ftilde from a scalar (vector-like) coupling
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
G = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]      # Euclidean gamma matrices
g5 = G[0] @ G[1] @ G[2] @ G[3]
assert all(np.allclose(G[i] @ G[j] + G[j] @ G[i], 2 * (i == j) * np.eye(4)) for i in range(4) for j in range(4))
sig = lambda m, n: (G[m] @ G[n] - G[n] @ G[m]) / 2
eps_plain = abs(np.trace(sig(0, 1) @ sig(2, 3)))
eps_g5 = abs(np.trace(g5 @ sig(0, 1) @ sig(2, 3)))
say("P4 tr(sigma01 sigma23) = %.1f (no epsilon term: a scalar-coupled a4 gives F^2 only) ; tr(g5 sigma01 sigma23) = %.1f (F Ftilde needs gamma5)" % (eps_plain, eps_g5))
# photon couples vector-like: sum over each Weyl pair of (Q_L^2 - Q_R^2) = 0 per generation
QL = [2/3]*6 + [-1/3]*6 + [0]*2 + [-1]*2 ; QR = [2/3]*6 + [-1/3]*6 + [0]*2 + [-1]*2
say("P4 parity-odd photon coefficient sum(Q_L^2) - sum(Q_R^2) per generation = %.1f -> no phi F Ftilde for the photon at tree level" % (sum(q*q for q in QL) - sum(q*q for q in QR)))
out["P4"] = dict(tr_plain=eps_plain, tr_g5=eps_g5)

# ---- P5: thawing quintessence (exponential potential) tuned to DESI w0; field excursion; couplings
def run(lam, V0):
    # y = [phi, dphi/dN]; N = ln a ; units M_P-bar = 1, H0 = 1 ; matter + radiation
    Or = 9.1e-5
    def H2(N, phi, dp):
        rho_m = 3 * OM * math.exp(-3 * N); rho_r = 3 * Or * math.exp(-4 * N); V = V0 * math.exp(-lam * phi)
        return (rho_m + rho_r + V) / (3 - dp * dp / 2)
    def rhs(N, y):
        phi, dp = y; h2 = H2(N, phi, dp); V = V0 * math.exp(-lam * phi)
        rho_m = 3 * OM * math.exp(-3 * N); rho_r = 3 * Or * math.exp(-4 * N)
        p_tot = rho_r / 3 + h2 * dp * dp / 2 - V; rho_tot = 3 * h2
        eps = 1.5 * (1 + p_tot / rho_tot)
        return [dp, -(3 - eps) * dp + lam * V / h2]
    sol = solve_ivp(rhs, [math.log(1 / 1101), 0], [0, 0], rtol=1e-9, atol=1e-12, dense_output=True)
    phi, dp = sol.y[:, -1]; h2 = H2(0, phi, dp); K = h2 * dp * dp / 2; V = V0 * math.exp(-lam * phi)
    return sol, (K - V) / (K + V), (K + V) / (3 * h2), phi, h2
def tune(lam):
    V0 = brentq(lambda v: run(lam, v)[2] - (1 - OM), 0.5, 500)
    return V0, run(lam, V0)
lam_fit = brentq(lambda l: tune(l)[1][1] - (-0.752), 0.5, 1.8)
V0, (sol, w0, Ode, dphi, h2) = tune(lam_fit)
w_half = None
Nh = math.log(1 / 1.5); ph, dph = sol.sol(Nh)
# CPL wa from w(a=2/3): w(a) = w0 + wa (1 - a)
def w_at(N):
    ph, dp = sol.sol(N); Or = 9.1e-5
    V = V0 * math.exp(-lam_fit * ph); rho_m = 3 * OM * math.exp(-3 * N); rho_r = 3 * Or * math.exp(-4 * N)
    h2 = (rho_m + rho_r + V) / (3 - dp * dp / 2); K = h2 * dp * dp / 2
    return (K - V) / (K + V)
wa = (w_at(Nh) - w0) / (1 - 1 / 1.5)
say("P5 thawing exponential quintessence tuned to w0 = -0.752 (DESI DR2+CMB+DESY5 [I]): lambda = %.3f, Omega_DE = %.4f, CPL wa ~ %.2f (DESI -0.86 +0.23 -0.20), field excursion since recombination dphi = %.3f M_P-bar" % (lam_fit, Ode, wa, dphi))
dphidt = math.sqrt(h2) * sol.y[1, -1] * H0 * MPB      # GeV^2 (dphi/dt = H dphi/dN)
beta = math.radians(0.277)                            # ACT DR6 + Planck joint [I: arXiv:2608.06480]
g = 2 * beta / (dphi * MPB)
say("P5 birefringence beta = (g/2) dphi: beta = 0.277 +- 0.057 deg needs g_phigamma = %.2e GeV^-1 = %.3f / M_P-bar (not fixed by the spectral action: P4)" % (g, g * MPB))
# alpha variation if the same field had phi F^2 / M coupling zeta: dalpha/alpha per yr = zeta * (dphi/dt)/M_P-bar
rate = dphidt / MPB * YR
zeta_max = 1e-18 / rate
say("P5 today dphi/dt / M_P-bar = %.2e /yr ; a phi F^2 coupling zeta/M_P-bar must satisfy zeta < %.1e (clock bound |alpha_dot/alpha| < ~1e-18 /yr [I, order of magnitude])" % (rate, zeta_max))
alpha_cassini = math.sqrt(2.3e-5 / 2)
say("P5 universal (dilaton-like) matter coupling: Cassini |gamma-1| = 2a^2/(1+a^2) < 2.3e-5 => a < %.1e" % alpha_cassini)
out["P5"] = dict(lam=lam_fit, w0=w0, wa_cpl=wa, Omega_DE=Ode, dphi=dphi, g_needed=g, g_MP=g * MPB, rate_per_yr=rate, zeta_max=zeta_max, cassini_alpha=alpha_cassini)
json.dump(out, open(os.path.join(HERE, "results_vac95.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_vac95.txt"), "w").write("\n".join(LOG) + "\n")
