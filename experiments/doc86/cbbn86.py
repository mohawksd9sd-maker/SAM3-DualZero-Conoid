"""Doc 86 (2): our own catalysed-BBN (CBBN) check for the stau NLSP.  Framework/questions: Shawn Dykes.

Computed here [D]:
 * binding energy E_b of the (4He stau^-) atom: radial Schroedinger equation for a 4He nucleus (Z = 2, reduced mass
   with m_stau) in the Coulomb field of a point charge -1, nucleus = uniform charged sphere of radius
   R = sqrt(5/3) r_ch, r_ch = 1.6755 fm [I, CODATA 4He charge radius];
 * the bound fraction f(T) = n(HeX)/n_X from the Saha equation.  Starting from f = 0 with f_Saha rising
   monotonically in time, a finite recombination rate (and the catalysis itself, which destroys HeX) can only keep
   f below f_Saha, so Saha is an upper bound on f [D].  Excited bound states are not included.
   Variants: nominal (our E_b, S = 0.04 MeV b) and conservative (point-nucleus E_b = 4 alpha^2 mu / 2, S = 0.3 MeV b);
 * the stau abundance Y_X(t) = Y_0 exp(-t/tau) with tau = tau(m_G) from doc 84 (Gamma = m^5/(48 pi m_G^2 Mbar_P^2)),
   Y_0 = kappa 1e-13 (m/100 GeV) from doc 81/84 (our micrOMEGAs freeze-out);
 * t(T) in the radiation era after e+e- annihilation (g_* = 3.36, g_s = 3.91);
 * the catalysed rate (HeX) + d -> 6Li + X with a Gamow-peak thermal average of a constant S-factor
   (charges +1 (d) on +1 (HeX), reduced mass ~ m_d), and Y(6Li)/H = int dt n_d <sigma v> n_HeX / n_H.
Citation-only [R], NOT computed here (nuclear three-body physics):
 * the S-factor of (HeX) + d -> 6Li + X: S = 0.04 MeV b (Hamaguchi, Hatsuda, Kamimura, Kino, Yanagida,
   hep-ph/0702274) and the earlier estimate S ~ 0.3 MeV b (Pospelov, hep-ph/0605215).  We therefore also report
   S_needed: the S-factor at which 6Li/H would reach the bound.  The verdict does not depend on S if S_needed is
   astronomically larger than either value.
Inputs [I]: eta_b = 6.1e-10, Y_p = 0.245, D/H = 2.53e-5 (all Planck/PDG); 6Li/H < 1e-11 (conservative; the
   halo-star 6Li plateau is now regarded as an upper limit, Asplund et al. 2006 and later reanalyses)."""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
ALPHA = 1 / 137.035999
HBARC = 197.3269804          # MeV fm
M_HE = 3727.379              # MeV  [I]
M_D = 1875.613               # MeV  [I]
M_U = 931.494                # MeV
R_CH = 1.6755                # fm   [I]
ZETA3 = 1.2020569
ETA_B, YP, DH = 6.1e-10, 0.245, 2.53e-5
LI6_BOUND = 1e-11
NB_OVER_S = ETA_B / 7.04        # n_b / s, s/n_gamma = 7.04 today
MPL = 1.22091e22             # MeV (non-reduced Planck mass)
MBARN_MEV_FM2 = 1e-27 / 1e-26  # 1 b = 100 fm^2; S in MeV b -> MeV fm^2 via *100


def binding_energy(m_x_mev=1e6, R_fm=None, n=3000, rmax=60.0):
    """Ground state of He(Z=2) around a point charge -1, nucleus a uniform sphere of radius R.  Finite differences."""
    R_fm = R_fm if R_fm is not None else math.sqrt(5 / 3) * R_CH
    mu = M_HE * m_x_mev / (M_HE + m_x_mev)
    r = np.linspace(rmax / n, rmax, n); h = r[1] - r[0]
    Z = 2.0
    V = np.where(r > R_fm, -Z * ALPHA * HBARC / r, -Z * ALPHA * HBARC / (2 * R_fm) * (3 - (r / R_fm) ** 2))
    k = HBARC ** 2 / (2 * mu)
    main = 2 * k / h ** 2 + V
    off = -k / h ** 2 * np.ones(n - 1)
    A = np.diag(main) + np.diag(off, 1) + np.diag(off, -1)
    return -float(np.linalg.eigvalsh(A)[0])     # MeV


def point_bohr(m_x_mev=1e6):
    mu = M_HE * m_x_mev / (M_HE + m_x_mev)
    return (2 * ALPHA) ** 2 * mu / 2


def n_gamma(T):              # MeV^3
    return 2 * ZETA3 / math.pi ** 2 * T ** 3


def time_of_T(T):            # s, after e+e- annihilation
    H = math.sqrt(8 * math.pi ** 3 * 3.36 / 90) * T * T / MPL      # MeV
    return 1 / (2 * H) * 6.582e-22


def saha_fraction(T, Eb, m_x_mev=1e6):
    mu = M_HE * m_x_mev / (M_HE + m_x_mev)
    nHe = YP / 4 * ETA_B * n_gamma(T)
    x = nHe * (2 * math.pi / (mu * T)) ** 1.5 * math.exp(min(Eb / T, 700))
    return x / (1 + x)


def sigv_const_S(T, S_mevb):
    """<sigma v> (fm^2 * c) for constant S-factor, charges 1*1, reduced mass m_d (HeX heavy). Gamow integral numeric."""
    mu = M_D
    S = S_mevb * 100.0                       # MeV fm^2
    EG = 2 * mu * (math.pi * ALPHA) ** 2     # Gamow energy, sigma = S/E exp(-sqrt(EG/E))
    E = np.geomspace(T * 1e-3, T * 200, 1500)
    f = np.exp(-E / T - np.sqrt(EG / E))
    I = np.trapezoid(f, E)
    return math.sqrt(8 / (math.pi * mu)) * T ** -1.5 * S * I      # in units of c * fm^2 (v in c)


def li6_over_h(Eb, Y0, tau_s, S_mevb, m_x_mev):
    """Y(6Li)/H = int dt n_d <sigma v> n_HeX / n_H, integrated over T from 100 keV to 1 keV."""
    Ts = np.geomspace(0.1, 1e-3, 800)
    ts = np.array([time_of_T(T) for T in Ts])
    C_FM_S = 2.998e23                         # fm/s
    MEV3_TO_FM3 = 1 / HBARC ** 3
    integrand = []
    for T, t in zip(Ts, ts):
        nb = ETA_B * n_gamma(T) * MEV3_TO_FM3                    # fm^-3
        nH = nb * (1 - YP); nd = DH * nH
        f = saha_fraction(T, Eb, m_x_mev)
        nX = Y0 / NB_OVER_S * math.exp(-t / tau_s) * nb            # Y0 = n_X / s (doc 81/84)
        rate = nd * sigv_const_S(T, S_mevb) * C_FM_S          # s^-1 per HeX
        integrand.append(rate * f * nX / nH)
    return float(np.trapezoid(integrand, ts))


def run():
    d84 = json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))
    out = dict(inputs=dict(eta_b=ETA_B, Yp=YP, DH=DH, li6_bound=LI6_BOUND, S_ref_mevb=[0.04, 0.3]), points=[])
    for p in d84["points"]:
        m = p["m_stau"] * 1e3
        Eb = binding_energy(m)
        Y0 = p["Y_stau"]
        scan = [r for r in p["scan"] if r["ok_had"] and r["ok_taum"] and r["ok_ntp"]]
        tau_max = max(r["tau"] for r in scan)
        # temperature where Saha gives f = 1/2
        Ts = np.geomspace(0.1, 1e-3, 4000)
        T_half = float(next(T for T in Ts if saha_fraction(T, Eb, m) > 0.5))
        row = dict(tag=p["tag"], m_stau=p["m_stau"], E_b_keV=Eb * 1e3, E_b_point_keV=point_bohr(m) * 1e3,
                   T_half_keV=T_half * 1e3, t_half_s=time_of_T(T_half), Y0=Y0, tau_max_s=tau_max,
                   nX_over_nb_0=Y0 / NB_OVER_S, Y_X_at_t_half=Y0 * math.exp(-time_of_T(T_half) / tau_max))
        Ebp = point_bohr(m)
        variants = dict(nominal=(Eb, 0.04), conservative=(Ebp, 0.3))   # (E_b, S [MeV b]); conservative = point-nucleus E_b, Pospelov S
        for lab, (E_use, S_use) in variants.items():
            li = li6_over_h(E_use, Y0, tau_max, 1.0, m)        # linear in S: value per MeV b
            row["li6_per_MeVb_" + lab] = li
            row["li6_" + lab] = S_use * li
            row["S_needed_MeVb_" + lab] = LI6_BOUND / li if li > 0 else float("inf")
            lo, hi = 1.0, 1e8
            for _ in range(40):
                mid = math.sqrt(lo * hi)
                if S_use * li6_over_h(E_use, Y0, mid, 1.0, m) > LI6_BOUND: hi = mid
                else: lo = mid
            row["tau_limit_s_" + lab] = lo
        row["cbbn_ok"] = row["li6_conservative"] < LI6_BOUND
        out["points"].append(row)
        print(json.dumps(row), flush=True)
    return out


if __name__ == "__main__":
    o = run()
    json.dump(o, open(os.path.join(HERE, "results_cbbn86.json"), "w"), indent=1)
