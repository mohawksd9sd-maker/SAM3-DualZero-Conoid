"""Doc 84: gravitino dark matter (thermal production vs T_R + stau-decay production) and the charged-stau NLSP
checks, on the doc 83 baseline spectrum (full SMDR, 2L gauge-threshold logs, M_W output).  Framework/questions:
Shawn Dykes.

Checked here, in-model [D]:
 * c_i of the thermal collision term from this model's field content at T_R (MSSM; the vector-like pair sits at
   Lambda ~ 7e15 GeV >> T_R so it is absent):  c_i = d(G_i) (C_A(G_i) + sum_chiral S_i), U(1) in g' normalisation.
 * the conversion omega_i / c_i from solving dn/dt + 3Hn = C with C ~ T^6 (radiation era, entropy conserved),
   with g_* = 228.75 counted from the field content.
 * g_i(T_R) from our own 3-loop MSSM running from the doc 83 M_S match; M_i(T_R) via the one-loop invariant M_i/g_i^2.
 * Gamma(stau -> tau G) = m^5/(48 pi m_G^2 Mbar_P^2) for m_G << m, rederived from the goldstino coupling
   (m^2/F) with F = sqrt(3) m_G Mbar_P (the F relation is the standard supergravity one [R]).
External and NOT re-derived [R]:
 * collision-term form and k_i = (1.266, 1.312, 1.271): Pradler-Steffen, PRD 75 (2007) 023509, hep-ph/0608344, Eq. 2,
   Table 1 (HTL resummation, valid for g_i << 1, i.e. T >> 1e6 GeV);
 * Omega_c h^2 = 0.120 +- 0.001 [I] Planck 2018 (arXiv:1807.06209);
 * CBBN tau_stau <~ 5e3 s: Pospelov, PRL 98 (2007) 231301, hep-ph/0605215;
 * hadronic-BBN bounds and the 4-body BR: doc 77 by-eye curves (KKMT arXiv:1709.01211; Steffen hep-ph/0605306);
 * thermal leptogenesis needs T_R >~ 3e9 GeV (as quoted in hep-ph/0608344, from Buchmuller-Di Bari-Plumacher);
 * stau yield kappa: our own micrOMEGAs freeze-out (doc 81), computed on the v4-scale spectrum, applied here at the
   rescaled mass (kappa varies slowly with m) [D, approximation]."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc83")); sys.path.insert(0, os.path.join(EXP, "doc77")); sys.path.insert(0, os.path.join(EXP, "doc76"))
import gauge2l83 as G2                                   # noqa: E402
from bbn77 import br_had, bound, UU_1TEV, TT_1TEV        # noqa: E402,F401  [R] by-eye curves
from fractions import Fraction as Fr                     # noqa: E402

MPBAR = 2.435e18; HBAR = 6.582e-25; ZETA3 = 1.2020569031595942
OMEGA_DM, OMEGA_ERR = 0.120, 0.001
RHO_OVER_S = 3.644e-9          # rho_c / (s0 h^2) in GeV  [I: from T0 = 2.7255 K, used in doc 81]
K_PS = (1.266, 1.312, 1.271)   # [R]
OMEGA_PS = (0.018, 0.044, 0.117)   # [R] quoted, compared against our derivation
TAU_CBBN = 5e3
T_LEPTO = 3e9
TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]


def c_coeffs():
    """c_i from the MSSM chiral content; U(1) in hypercharge (g') normalisation."""
    chir = [(r, 3) for r in G2.MATTER] + [(G2.HU, 1), (G2.HD, 1)]
    out = []
    for i in range(3):
        sS = sum(G2.S(r, i) * m for r, m in chir)
        if i == 0:
            sS = sS * Fr(5, 3)          # GUT -> hypercharge normalisation: sum Y^2 dims
        out.append(G2.DG[i] * (G2.CG[i] + sS))
    return out


def gstar_mssm():
    bos = 12 * 2 + 4 * 2 + 3 * 15 * 2          # gauge, 2 Higgs doublets, sfermions
    fer = 3 * 15 * 2 + 4 * 2 + 12 * 2          # SM fermions, higgsinos, gauginos (Weyl x 2)
    return bos + 7 / 8 * fer


def omega_over_c(gs=None):
    """Omega h^2 per unit [c g^2 (1+M^2/3m^2) ln(k/g)] at m_G = 100 GeV, T_R = 1e10 GeV."""
    gs = gs or gstar_mssm()
    T = 1e10
    C = 3 * ZETA3 * T ** 6 / (16 * math.pi ** 3 * MPBAR ** 2)
    H = math.sqrt(math.pi ** 2 * gs / 90) * T * T / MPBAR
    s = 2 * math.pi ** 2 / 45 * gs * T ** 3
    Y = C / (H * s)            # integral over T < T_R of C/(H s T) dT, C/(Hs) ~ T
    return 100.0 * Y / RHO_OVER_S


def width_goldstino_check(m=1000.0, mG=10.0):
    """two-body: |M|^2 = (m^2/F)^2 * 2 p.k = m^6/F^2 (massless tau, goldstino), Gamma = |p| |M|^2 / (8 pi m^2)"""
    F = math.sqrt(3) * mG * MPBAR
    return (m / 2) * (m ** 6 / F ** 2) / (8 * math.pi * m * m), m ** 5 / (48 * math.pi * mG ** 2 * MPBAR ** 2)


def lifetime_s(m, mG):
    return HBAR / (m ** 5 / (48 * math.pi * mG ** 2 * MPBAR ** 2) * (1 - (mG / m) ** 2) ** 4)


def omega_tp(TR, mG, g_TR, M_TR, c=None, k=K_PS):
    c = c or [float(x) for x in c_coeffs()]
    w = omega_over_c()
    return sum(w * c[i] * g_TR[i] ** 2 * (1 + M_TR[i] ** 2 / (3 * mG ** 2)) * math.log(k[i] / g_TR[i])
               for i in range(3)) * (TR / 1e10)
