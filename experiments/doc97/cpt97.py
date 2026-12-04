"""Doc 97: the CPT-symmetric universe (Boyle-Finn-Turok) as the 'Big Bang = central junction' framework.
Everything that can be computed from first principles is computed here; data are labelled [I].  Questions: Shawn Dykes.
 1. Landau-Zener check of the Bogoliubov coefficient for a fermion with conformal-time mass mu = gamma*tau.
 2. Dark-matter nu_R mass from the CPT vacuum (|beta_+| = sin(lambda/2), sin(lambda) = exp(-pi p^2/2gamma)) and Omega_c h^2.
 3. Lightest neutrino massless => Sigma m_nu and m_bb (NuFIT 6.0), vs DESI DR2 and KamLAND-Zen.
 4. Dimension-zero-field perturbations (Boyle-Turok 2023): n_s = 1 - 7 alpha_3(M_P)/pi and the amplitude, with our own SM running,
    vs ACT DR6 / SPT-3G / DESI DR2 (2025).
 5. r = 0 vs BICEP/Keck + SPT (2025-26)."""
import json, math, os
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []; OUT = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
MPB = 2.435e18; MPL = 1.2209e19

# ---- 1. Landau-Zener: i d/dtau (u1,u2) = [[g tau, p],[p, -g tau]] (u1,u2); |beta|^2 = exp(-pi p^2/g)
def lz(p, g=1.0, T=60.0):
    # start in the adiabatic negative-energy state at tau=-T, evolve to +T, project on the positive-energy adiabatic state
    def H(t): return np.array([[g * t, p], [p, -g * t]], complex)
    def ev(t):
        w, v = np.linalg.eigh(H(t)); return w, v
    w, v = ev(-T); u0 = v[:, 0]
    sol = solve_ivp(lambda t, u: -1j * (H(t) @ u), [-T, T], u0, rtol=1e-10, atol=1e-12, method="DOP853")
    w, v = ev(T); return 1 - abs(np.vdot(v[:, 0], sol.y[:, -1])) ** 2   # ending on the positive-energy branch (diabatic passage) = pair creation
lzr = {p: (lz(p), math.exp(-math.pi * p * p)) for p in (0.2, 0.5, 0.8, 1.2)}
for p, (num, ex) in lzr.items():
    say("1  Landau-Zener p/sqrt(gamma)=%.1f : numeric |beta|^2 = %.6f ; exp(-pi p^2/gamma) = %.6f" % (p, num, ex))
OUT["lz"] = {str(k): v for k, v in lzr.items()}

# ---- 2. DM mass from the CPT-symmetric vacuum
# n a^3 = g_h \int d^3p/(2pi)^3 |beta_+|^2,  |beta_+|^2 = sin^2(lambda/2) = (1 - sqrt(1 - e^{-pi p^2/gamma}))/2
# p = sqrt(gamma/pi) q  =>  n a^3 = (gamma/pi)^{3/2} * g_h/(2 pi^2) * \int q^2 (1 - sqrt(1-e^{-q^2}))/2 dq
Iq = quad(lambda q: q * q * (1 - math.sqrt(max(0.0, 1 - math.exp(-q * q)))) / 2, 0, 12, limit=200)[0]
Iq_full = quad(lambda q: q * q * math.exp(-q * q), 0, 12)[0]     # in-out vacuum (|beta|^2) for comparison
gh = 2   # Majorana: two helicities
def m_dm(gstar=106.75, gstars=106.75, I=Iq, Ohm=0.1200):
    rho_c_h2 = 1.05368e-5; s0 = 2891.2                               # GeV cm^-3, cm^-3 [I: PDG]
    target = Ohm * rho_c_h2 / s0                                       # rho_DM/s today (GeV)
    # gamma = m * alpha, alpha = a' = sqrt(pi^2 g*/90) (aT)^2 / M_Pbar ; s a^3 = (2 pi^2/45) g*s (aT)^3
    C = (math.sqrt(math.pi ** 2 * gstar / 90) / MPB) ** 1.5 / math.pi ** 1.5 * gh / (2 * math.pi ** 2) * I / (2 * math.pi ** 2 / 45 * gstars)
    # rho/s = m * C * m^{3/2}  => m = (target/C)^{2/5}
    return (target / C) ** 0.4, target
mdm, tgt = m_dm()
say("2  CPT vacuum integral I = %.5f (in-out vacuum would be %.5f) ; rho_DM/s = %.4e GeV" % (Iq, Iq_full, tgt))
say("2  DM nu_R mass (g* = 106.75): M_1 = %.3e GeV  [BFT 2018 quote: 4.8e8 GeV]" % mdm)
var = {"g*=106.75+3.5 (3 nu_R x 7/8 x 2... as g*=110.25)": m_dm(110.25, 110.25)[0], "Omega_c h^2 = 0.118 (P-ACT-LB)": m_dm(Ohm=0.118)[0],
       "in-out vacuum instead of CPT vacuum": m_dm(I=Iq_full)[0]}
for k, v in var.items(): say("2   variant %-45s M_1 = %.3e GeV" % (k, v))
OUT["dm"] = dict(I=Iq, I_inout=Iq_full, M1=mdm, target=tgt, variants=var)

# ---- 3. m1 = 0
NO = dict(s12=0.308, s13=0.02215, dm21=7.49e-5, dm31=2.513e-3)     # NuFIT 6.0 IC24+SK [I: arXiv:2410.05380]
m2, m3 = math.sqrt(NO["dm21"]), math.sqrt(NO["dm31"])
Sig = m2 + m3
c13 = 1 - NO["s13"]; a = NO["s12"] * c13 * m2; b = NO["s13"] * m3
mbb = (abs(a - b), a + b)
say("3  lightest neutrino massless (NO): Sigma m_nu = %.4f eV (DESI DR2+CMB < 0.0642 [I]) ; m_bb in [%.2f, %.2f] meV (KamLAND-Zen < 28-122 meV [I])" % (Sig, 1e3 * mbb[0], 1e3 * mbb[1]))
IOs = math.sqrt(2.484e-3) + math.sqrt(2.484e-3 + 7.49e-5)
say("3  IO with m3 = 0 would give Sigma = %.4f eV: excluded by DESI DR2 at 95%% ; so the framework needs NO" % IOs)
OUT["nu"] = dict(sum_NO=Sig, sum_IO=IOs, mbb_meV=[1e3 * mbb[0], 1e3 * mbb[1]], desi=0.0642)

# ---- 4. dimension-zero perturbations: SM gauge running to the Planck scale (2-loop gauge, 1-loop top) [D]
def run_sm(mu_end):
    aem, s2w, a3 = 1 / 127.951, 0.23122, 0.1180                         # MS-bar at M_Z [I: PDG 2024]
    gY = math.sqrt(4 * math.pi * aem / (1 - s2w)); g2 = math.sqrt(4 * math.pi * aem / s2w); g3 = math.sqrt(4 * math.pi * a3)
    yt = 0.9369 * 1.0                                                   # y_t(M_Z) MS-bar (approx) [R]
    b = np.array([41 / 6, -19 / 6, -7.0])                               # SM normalisation (g_Y not GUT-normalised)
    B = np.array([[199 / 18, 9 / 2, 44 / 3], [3 / 2, 35 / 6, 12], [11 / 6, 9 / 2, -26]])
    ct = np.array([17 / 6, 3 / 2, 2])
    def f(t, y):
        g = y[:3]; yt = y[3]; K = 16 * math.pi ** 2
        dg = g ** 3 * b / K + g ** 3 * (B @ (g ** 2) - ct * yt ** 2) / K ** 2
        dyt = yt * (4.5 * yt ** 2 - 8 * g[2] ** 2 - 9 / 4 * g[1] ** 2 - 17 / 12 * g[0] ** 2) / K
        return np.concatenate([dg, [dyt]])
    s = solve_ivp(f, [math.log(91.1876), math.log(mu_end)], [gY, g2, g3, yt], rtol=1e-10)
    g = s.y[:3, -1]; return g ** 2 / (4 * math.pi)
dz = {}
for lab, mu in (("M_Pbar", MPB), ("M_Pl", MPL)):
    aY, a2, a3 = run_sm(mu)
    cb = 125 / 108 * aY ** 2 - 95 / 72 * a2 ** 2 - 49 / 6 * a3 ** 2      # Boyle-Turok eq. (4) [R]
    PR = 9 * 125 / (7 * (2 * math.pi) ** 4) * (cb / 106.25) ** 2       # eq. (13) [R]
    ns = 1 - 7 * a3 / math.pi                                            # eq. (15)-(16) [R]
    kstar = 0.05 / 3.0857e22; kP = 2 * math.pi / 1e-3                     # m^-1 ; k_P = 2pi/(1 mm) [R]
    L = math.log(kstar / kP)
    A_self = PR * math.exp((ns - 1) * L)
    dz[lab] = dict(aY=aY, a2=a2, a3=a3, cb=cb, PR_kP=PR, ns=ns, A_self=A_self)
    say("4  at %-6s: alpha_Y=%.4f alpha_2=%.4f alpha_3=%.4f ; c_beta=%.5f ; P_R(k_P)=%.3e ; n_s = 1-7a3/pi = %.4f ; A_s(k*) self-consistent = %.2e" % (
        lab, aY, a2, a3, cb, PR, ns, A_self))
data_ns = {"CMB-SPA (Planck+ACT+SPT 2025)": (0.9684, 0.0030), "P-ACT-LB (ACT DR6 2025)": (0.9743, 0.0034), "CMB-SPA + DESI DR2": (0.9728, 0.0027),
           "SPA+BK (arXiv:2512.10613)": (0.9682, 0.0032), "Planck 2018 (no running)": (0.9649, 0.0042)}
pulls = {}
for lab0 in ("M_Pbar", "M_Pl"):
    for k, (v, e) in data_ns.items():
        pulls[lab0 + " | " + k] = (v - dz[lab0]["ns"]) / e
for k, v in pulls.items(): say("4  pull (data - prediction)/sigma, %-45s: %+.1f sigma" % (k, v))
As = 2.10e-9                                                        # [I: Planck 2018, ln(1e10 A_s) = 3.044]
for lab0 in ("M_Pbar", "M_Pl"):
    A_dat = dz[lab0]["PR_kP"] * math.exp((0.9684 - 1) * math.log((0.05 / 3.0857e22) / (2 * math.pi / 1e-3)))
    dz[lab0]["A_with_data_ns"] = A_dat
    say("4  amplitude: self-consistent %.2e ; with measured n_s = 0.9684: %.2e ; measured A_s = 2.10e-9 (ratios %.2f, %.2f)" % (
        dz[lab0]["A_self"], A_dat, dz[lab0]["A_self"] / As, A_dat / As))
OUT["dimzero"] = dict(points=dz, pulls=pulls, data_ns=data_ns)

# ---- 5. tensors
r_lim = dict(BK18_official=0.036, SPA_BK_2025=0.034, BK_SPT_Planck_WMAP_2026=0.033)
say("5  prediction r = 0 (no primordial long-wavelength tensors) ; data: r < 0.036 (BK18), < 0.034 (SPA+BK, 2025), < 0.033 (BK+SPTpol+SPT-3G+Planck+WMAP, 2026) [I] -> consistent ; sigma(r) ~ 1e-3 expected from SO / South Pole Observatory / LiteBIRD in the 2030s [I]")
OUT["r"] = r_lim
json.dump(OUT, open(os.path.join(HERE, "results_cpt97.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_cpt97.txt"), "w").write("\n".join(LOG) + "\n")
