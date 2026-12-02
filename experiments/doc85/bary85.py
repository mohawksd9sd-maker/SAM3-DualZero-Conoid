"""Doc 85 (1): low-T_R baryogenesis for SAM-3.  Everything derived here except the constants marked [R]/[I].
Framework/questions: Shawn Dykes.

Field content used: MSSM chiral superfields (Q,u,d,L,e,H_u,H_d) x R-parity as a grading of the finite spectral
triple (doc 76, BvdBvS) + nu_R with Majorana mass (CCM finite triple; type-I seesaw, doc 04) whose mass is NOT
derived (doc 04: geometric runs only) [U].  B-L is not gauged below Lambda in the doc 75-84 candidate.
"""
import itertools, math
from fractions import Fraction as Fr

MPBAR = 2.435e18
YB_OBS = 8.7e-11       # [I] Planck 2018: Omega_b h^2 = 0.0224 -> eta = 6.1e-10, Y_B = eta/7.04
C_SPH_SM = Fr(28, 79)  # [R] Harvey-Turner: B = (8Nf+4NH)/(22Nf+13NH) (B-L); sparticles >= 0.87 TeV are gone at T_sph ~ 130 GeV -> SM, NH=1
M_ATM = 0.0501e-9      # [I] sqrt(dm^2_31) ~ 0.0501 eV (NuFIT 5)
# (name, SU3 rep as triality t (3 -> 1, 3bar -> 2), SU2 doublet?, Y, B, L)
F = {"Q": (1, 1, Fr(1, 6), Fr(1, 3), 0), "u": (2, 0, Fr(-2, 3), Fr(-1, 3), 0), "d": (2, 0, Fr(1, 3), Fr(-1, 3), 0),
     "L": (0, 1, Fr(-1, 2), 0, 1), "e": (0, 0, Fr(1), 0, -1), "Hu": (0, 1, Fr(1, 2), 0, 0), "Hd": (0, 1, Fr(-1, 2), 0, 0)}


def harvey_turner(nf, nh):
    return Fr(8 * nf + 4 * nh, 22 * nf + 13 * nh)


def invariant_necessary(mono):
    """necessary conditions for a gauge-invariant holomorphic monomial: sum Y = 0, triality 0 mod 3, even number of doublets"""
    Y = sum(F[f][2] for f in mono); t = sum(F[f][0] for f in mono) % 3; d = sum(F[f][1] for f in mono) % 2
    return Y == 0 and t == 0 and d == 0


def Rparity_even(mono):
    BL = sum(F[f][3] - F[f][4] for f in mono)
    return (3 * BL) % 2 == 0


def BL(mono):
    return sum(F[f][3] - F[f][4] for f in mono)


DIRECTIONS = {"LHu": ("L", "Hu"), "udd": ("u", "d", "d"), "QdL": ("Q", "d", "L"), "LLe": ("L", "L", "e"),
              "QQQL": ("Q", "Q", "Q", "L"), "QuQd": ("Q", "u", "Q", "d"), "QuLe": ("Q", "u", "L", "e"), "uude": ("u", "u", "d", "e")}


def lifting_order(direction):
    """lowest n of a pure-power lifting term W ~ Phi^k (Phi = the direction's monomial) allowed by gauge + R-parity.
    (Mixed terms Phi^k X with X another field: no MSSM field is a gauge singlet below M_N, so none exist.)"""
    mono = DIRECTIONS[direction]
    assert invariant_necessary(mono)
    for k in (1, 2, 3):
        if Rparity_even(mono * k):
            return k * len(mono), k
    return None


def Y_AD(n, TR, m_phi, M, a_delta=1.0, mA_over_mphi=1.0, lam=1.0):
    """Affleck-Dine yield (derived in the note): phi_osc = (m_phi M^(n-3)/lam)^(1/(n-2)) at H = m_phi,
    n_osc = 2 a delta m_A lam phi^n / (M^(n-3) m_phi) ; Y = n_osc / (3 Mp^2 m_phi^2) * (3/4) T_R  (inflaton-MD until T_R)."""
    phi = (m_phi * M ** (n - 3) / lam) ** (1.0 / (n - 2))
    mA = mA_over_mphi * m_phi
    n_osc = 2 * a_delta * mA * lam * phi ** n / (M ** (n - 3) * m_phi)
    return n_osc / (3 * MPBAR ** 2 * m_phi ** 2) * 0.75 * TR, phi


def m_nu1_needed(TR, m_phi, vu=174.0, a_delta=1.0, mA_over_mphi=1.0):
    """LH_u (n=4): W = (L H_u)^2/(2M), m_nu1 = v_u^2/M.  Solve Y_B = c_sph Y_L for M -> m_nu1 (GeV)."""
    YL = YB_OBS / float(C_SPH_SM)
    # Y_AD(n=4) = a delta (mA/mphi) M TR / (2 Mp^2)
    M = YL * 2 * MPBAR ** 2 / (a_delta * mA_over_mphi * TR)
    return vu * vu / M, M


def nonthermal_TR_min(vu=174.0, BR=1.0):
    """inflaton -> N1 N1, N1 decays: Y_L = (3/2) BR eps1 T_R/m_inf (derived); eps1 <= 3 M1 m_atm/(16 pi vu^2) [R Davidson-Ibarra];
    best case M1 = m_inf/2 -> Y_L = 9 BR T_R m_atm/(64 pi vu^2)."""
    YL = YB_OBS / float(C_SPH_SM)
    return YL * 64 * math.pi * vu * vu / (9 * BR * M_ATM)
