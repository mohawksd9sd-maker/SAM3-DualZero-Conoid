"""Doc 87 (1): hadronic branching ratio of the stau NLSP, stau_1 -> tau G~ q qbar, computed here.
Framework/questions: Shawn Dykes.

Model [D unless marked]:
 * stau_1 = stau_R (|F11|^2 <= 5e-4, doc 86), m_tau = 0; gravitino in the goldstino limit (m_G/m <= 0.07 at every
   allowed point), F = sqrt(3) m_G Mbar_P (the F relation is the standard supergravity one [R], as in doc 84).
 * Non-derivative goldstino couplings: Yukawa y = m_stau^2/F (tau_R, stau_R, G~), and the gaugino-goldstino-field
   strength vertex C [qslash, gamma^mu] for the bino.  C is fixed numerically by Gamma(B~ -> G~ B) = M1^5/(16 pi F^2)
   (same normalisation as the Yukawa: Gamma(stau -> tau G~) = m^5/(16 pi F^2)).
 * Since stau_R and tau_R carry only hypercharge and chi_1 is a pure bino (N11 = 0.99998), the whole
   stau -> tau G~ V* current couples to the B field.  Diagrams: (a) emission from the stau, (b) emission from the tau,
   (c) bino exchange stau -> tau B~* -> tau G~ V*.  (a)+(b) and (c) are separately gauge invariant (checked: the
   q_mu q_nu contraction of the summed |M|^2 vanishes).  The relative sign eta = +-1 of (c) vs (a)+(b) depends on
   phase conventions we have not fixed independently, so BOTH signs are computed and reported as a band.
 * B = cW A - sW Z: V* = gamma* and Z*, with the quark couplings and the Z propagator on the hadronic side.
   dGamma/dQ^2 = (1/2pi) Gamma_3^(-g)(Q^2) Q^2 sum_q N_c (|A_q|^2 + |B_q|^2)/(12 pi) (1 + alpha_s/pi),
   Gamma_3^(-g) = the 3-body width into a vector of mass Q with polarisation sum -g (exact here by gauge invariance).
   Quarks u d s c b t open at Q > 2 m_q [I masses].  Hadronic: Q > Q_min = 2 GeV [C] (variant 1 GeV).
Not included [U]: higgsino exchange (tau_L final state, y_tau ~ 0.67 coupling, goldstino-higgsino-Z/h vertices
 suppressed by v/F-type terms), h/H-mediated q qbar, the helicity-3/2 gravitino components (suppressed by m_G^2/m^2)."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc86"))
import spectra86 as SP   # noqa: E402

MPBAR = 2.435e18
ALPHA = 1 / 128.0; SW2 = 0.2312; MZ, GZ = 91.1876, 2.4952; ALPHAS_MZ = 0.118
E = math.sqrt(4 * math.pi * ALPHA); SW, CW = math.sqrt(SW2), math.sqrt(1 - SW2)
GP = E / CW
QUARKS = [("d", -1 / 3, -0.5, 0.0), ("u", 2 / 3, 0.5, 0.0), ("s", -1 / 3, -0.5, 0.1), ("c", 2 / 3, 0.5, 1.5),
          ("b", -1 / 3, -0.5, 4.8), ("t", 2 / 3, 0.5, 172.5)]

# Dirac matrices (Dirac rep), metric (+,-,-,-)
I2 = np.eye(2); Z2 = np.zeros((2, 2))
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
G0 = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
GS = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
GAM = np.array([G0] + GS)                       # gamma^mu
G5 = 1j * GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
PR = (np.eye(4) + G5) / 2
MET = np.diag([1.0, -1, -1, -1])


def slash(p):                                   # p: (...,4) contravariant -> (...,4,4)
    pl = p * np.array([1, -1, -1, -1])
    return np.einsum("...m,mab->...ab", pl, GAM)


def dot(a, b):
    return a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)


def C_vertex(M1, F):
    """|C| such that Gamma(B~ -> G~ B) = M1^5 / (16 pi F^2) with vertex C [qslash, gamma^mu] (massless G~, B)."""
    k = np.array([M1, 0, 0, 0.0]); q = np.array([M1 / 2, 0, 0, M1 / 2]); p2 = k - q
    tot = 0.0
    for mu in range(4):
        for nu in range(4):
            Vm = slash(q) @ GAM[mu] - GAM[mu] @ slash(q)
            Vn = slash(q) @ GAM[nu] - GAM[nu] @ slash(q)
            Vnbar = G0 @ Vn.conj().T @ G0
            tot += -MET[mu, nu] * np.trace(slash(p2) @ Vm @ (slash(k) + M1 * np.eye(4)) @ Vnbar).real
    msq = tot / 2                               # average over B~ spin, C = 1
    gam_C1 = (M1 / 2) / (8 * math.pi * M1 ** 2) * msq
    return math.sqrt(M1 ** 5 / (16 * math.pi * F ** 2) / gam_C1)


def gamma3_minus_g(m, mG, M1, F, Q, eta, n=70, qcheck=False):
    """3-body width stau -> tau G~ V(Q) summed with -g_{mu nu}, unit B coupling (g' stripped)."""
    y = m * m / F
    C = C_vertex(M1, F)
    m12min, m12max = mG ** 2, (m - Q) ** 2
    if m12max <= m12min:
        return 0.0, 0.0
    u = (np.arange(n) + 0.5) / n
    s12 = m12min + (m12max - m12min) * u                          # (p1+p2)^2
    tot = 0.0; qq_tot = 0.0
    for a in s12:
        # p1 (tau) and p2 (G~) in their rest frame; ranges of m23^2
        E2s = (a + mG ** 2) / (2 * math.sqrt(a)); E3s = (m * m - a - Q * Q) / (2 * math.sqrt(a))
        p2s = math.sqrt(max(E2s ** 2 - mG ** 2, 0)); p3s = math.sqrt(max(E3s ** 2 - Q * Q, 0))
        lo = (E2s + E3s) ** 2 - (p2s + p3s) ** 2; hi = (E2s + E3s) ** 2 - (p2s - p3s) ** 2
        w = (np.arange(n) + 0.5) / n
        s23 = lo + (hi - lo) * w
        # build momenta in stau rest frame: q along z; p1,p2 from invariants
        Eq = (m * m + Q * Q - a) / (2 * m); pq = math.sqrt(max(Eq ** 2 - Q * Q, 0))
        q = np.array([Eq, 0, 0, pq])
        s13 = m * m + mG ** 2 + Q * Q - a - s23                   # (p1+q)^2, m_tau = 0
        E1 = (m * m - s23) / (2 * m)                              # p1 = P - (p2+q), (p2+q)^2 = s23
        # angle between p1 and q from s13 = Q^2 + 2(E1 Eq - |p1| pq cos)
        cth = np.clip((Q * Q + 2 * E1 * Eq - s13) / (2 * E1 * pq + 1e-300), -1, 1)
        sth = np.sqrt(1 - cth ** 2)
        p1 = np.stack([E1, E1 * sth, 0 * E1, E1 * cth], -1)
        P = np.array([m, 0, 0, 0.0])
        p2 = P - p1 - q
        Pq = P - q; p1q = p1 + q; k = p2 + q
        S_a = (Pq[None, :] - q[None, :] * 0 + (P - q)[None, :] * 0)  # placeholder (not used)
        den_a = dot(Pq, Pq) - m * m
        den_b = dot(p1q, p1q)
        den_c = dot(k, k) - M1 * M1
        sl_p1 = slash(p1); sl_p2m = slash(p2) - mG * np.eye(4); sl_q = slash(q)
        sl_p1q = slash(p1q); sl_mk = -slash(k) + M1 * np.eye(4)
        Gm = []
        for mu in range(4):
            ga = ((2 * P - q)[mu] * MET[mu, mu] * 0 + (2 * P - q)[mu]) / den_a      # (2P-q)^mu (contravariant)
            A = (-1.0) * y * ga[..., None, None] * PR                                   # Y = -1
            B = (-1.0) * y * np.einsum("ab,nbc,cd->nad", GAM[mu], sl_p1q, PR) / den_b[:, None, None]
            Cc = eta * math.sqrt(2) * C * np.einsum("ab,nbc,cd->nad", PR, sl_mk, (sl_q @ GAM[mu] - GAM[mu] @ sl_q)) / den_c[:, None, None]
            Gm.append(A + B + Cc)
        Gm = np.array(Gm)                                              # (4, n, 4, 4) upper index mu
        Gbar = np.einsum("ab,mncb,cd->mnad", G0, Gm.conj(), G0)       # gamma0 Gamma^dagger gamma0
        T = np.einsum("nab,mnbc,ncd,lnda->nml", sl_p1, Gm, sl_p2m, Gbar).real   # Tr[p1 G^mu (p2-mG) Gbar^nu]
        msq = -np.einsum("ml,nml->n", MET, T)
        ql = q * np.array([1, -1, -1, -1])
        qq = np.einsum("m,l,nml->n", ql, ql, T)
        # Dalitz measure: dGamma = |M|^2 / (32 (2pi)^3 m^3) ds12 ds23
        tot += np.sum(msq) * (hi - lo) / n
        qq_tot += np.sum(np.abs(qq)) * (hi - lo) / n
    norm = (m12max - m12min) / n / (32 * (2 * math.pi) ** 3 * m ** 3)
    return tot * norm, qq_tot * norm


def hadronic_factor(Q):
    s = Q * Q
    tot = 0.0
    for _, Qq, T3, mq in QUARKS:
        if Q <= 2 * mq:
            continue
        gL = E / (SW * CW) * (T3 - Qq * SW2); gR = E / (SW * CW) * (-Qq * SW2)
        prop = 1 / complex(s - MZ * MZ, MZ * GZ)
        A = GP * (CW * E * Qq / s - SW * gL * prop)
        B = GP * (CW * E * Qq / s - SW * gR * prop)
        tot += 3 * (abs(A) ** 2 + abs(B) ** 2)
    a_s = ALPHAS_MZ / (1 + ALPHAS_MZ * 7 / (4 * math.pi) * math.log(max(s, 4.0) / MZ ** 2))   # 1-loop, nf = 5 [I]
    return tot * (1 + a_s / math.pi)


def br_had(m, mG, M1, eta, Qmin=2.0, nQ=36, n=50, return_spectrum=False):
    F = math.sqrt(3) * mG * MPBAR
    G2 = m ** 5 / (16 * math.pi * F ** 2) * (1 - mG ** 2 / m ** 2) ** 4
    Qmax = m - mG
    Qs = np.unique(np.concatenate([np.geomspace(Qmin, Qmax * 0.999, nQ), np.linspace(MZ - 8, MZ + 8, 9)]))
    Qs = Qs[(Qs >= Qmin) & (Qs < Qmax)]
    dG = []
    for Q in Qs:
        g3, _ = gamma3_minus_g(m, mG, M1, F, Q, eta, n=n)
        dG.append(g3 / (2 * math.pi) * Q * Q * hadronic_factor(Q) / (12 * math.pi) * 2 * Q)   # d/dQ = 2Q d/dQ^2
    dG = np.array(dG)
    G4 = float(np.trapezoid(dG, Qs))
    out = G4 / G2
    if return_spectrum:
        return out, Qs, dG / G2
    return out


def ward_check(m=1000.0, mG=10.0, M1=1100.0, Q=50.0, eta=1.0):
    F = math.sqrt(3) * mG * MPBAR
    g3, qq = gamma3_minus_g(m, mG, M1, F, Q, eta, n=20)
    return qq / g3


def photon_limit_check(m=1000.0, mG=1.0, M1=1100.0):
    """Gamma_3 at small Q for eta = 0 (only a+b) times ... is IR-log enhanced: ratio of Q = 1 and Q = 10 GeV (sanity)."""
    F = math.sqrt(3) * mG * MPBAR
    return gamma3_minus_g(m, mG, M1, F, 1.0, 0.0, n=30)[0], gamma3_minus_g(m, mG, M1, F, 10.0, 0.0, n=30)[0]


if __name__ == "__main__":
    print("ward |q q T| / (-g T):", ward_check(), ward_check(eta=-1.0), ward_check(eta=0.0))
    print("C check:", C_vertex(1000.0, 1e20))
