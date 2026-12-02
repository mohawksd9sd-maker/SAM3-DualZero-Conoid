"""Doc 83: two-loop gauge-coupling threshold LOGARITHMS at Q = M_S, derived here from the field content of this
model (MSSM states heavier than the SM, vector-like pair at Lambda so absent), not taken from a paper.

Derivation (RG consistency / stepwise decoupling, leading log at two loops):
  d alpha_i^-1/dlnQ = -b_i/(2 pi) - (sum_j b_ij g_j^2 - c_i)/(32 pi^3),
  c_i = sum over Yukawa-type vertices v of N_v y_v^2 (C2_i(R1)+C2_i(R2))/d(G_i)   (two Weyl fermions R1, R2),
so a state p present only above m_p shifts
  alpha_i^-1,MSSM(Q) - alpha_i^-1,SM(Q) = sum_p [b_i^p/(2 pi) + (sum_j b^p_ij g_j^2 - c_i^p)/(32 pi^3)] ln(m_p/Q)
                                          + one-loop DR->MS constant + (two-loop constants, NOT included).
Group-theory pieces (one- and two-loop gauge coefficients for Weyl fermions / complex scalars, Yukawa trace) are
implemented below; they are CHECKED in check83.py by reproducing the repo's full SM and MSSM two-loop gauge beta
coefficients (incl. the gaugino 'Yukawa' g-terms and the y_t, y_b, y_tau terms) and by reproducing the log
dependence of the one-loop BGSS factors fg1..fg3 in thr72.  Vertices with several heavy fields get the heaviest
mass (stepwise-decoupling approximation).  GUT-normalised U(1).  Framework/questions: Shawn Dykes."""
import math
from fractions import Fraction as Fr

# reps: (dim3, dim2, Y)
C2_3 = {1: Fr(0), 3: Fr(4, 3), 8: Fr(3)}
S_3 = {1: Fr(0), 3: Fr(1, 2), 8: Fr(3)}
C2_2 = {1: Fr(0), 2: Fr(3, 4), 3: Fr(2)}
S_2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}
CG = [Fr(0), Fr(2), Fr(3)]          # C2(adjoint) for U(1)_GUT, SU(2), SU(3)
DG = [1, 3, 8]


def C2(rep, i):
    d3, d2, Y = rep
    return [Fr(3, 5) * Y * Y, C2_2[d2], C2_3[d3]][i]


def S(rep, i):
    d3, d2, Y = rep
    return [Fr(3, 5) * Y * Y * d3 * d2, S_2[d2] * d3, S_3[d3] * d2][i]


def dim(rep):
    return rep[0] * rep[1]


def b1(field):
    kind, rep, mult = field
    return [(Fr(2, 3) if kind == "W" else Fr(1, 3)) * S(rep, i) * mult for i in range(3)]


def b2(field):
    """two-loop gauge coefficients b_ij (j = coupling g_j^2) of one Weyl fermion ('W') or complex scalar ('S')"""
    kind, rep, mult = field
    out = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if kind == "W":
                v = S(rep, i) * ((Fr(10, 3) * CG[i] if i == j else 0) + 2 * C2(rep, j))
            else:
                v = S(rep, i) * ((Fr(2, 3) * CG[i] if i == j else 0) + 4 * C2(rep, j))
            out[i][j] = v * mult
    return out


def pure_gauge():
    return [[(-Fr(34, 3) * CG[i] ** 2 if i == j else Fr(0)) for j in range(3)] for i in range(3)], \
           [-Fr(11, 3) * CG[i] for i in range(3)]


def yuk_coeff(R1, R2, N):
    """c_i / y^2 for a Yukawa vertex y * phi * psi1 * psi2 with N terms in the invariant contraction."""
    return [Fr(N) * (C2(R1, i) + C2(R2, i)) / DG[i] for i in range(3)]


def gaugino_coeff(rep, j, mult=1):
    """c_i / g_j^2 for the vertex sqrt2 g_j lambda_j^a phi^* T^a psi of a chiral multiplet in rep (times mult)."""
    out = []
    for i in range(3):
        v = dim(rep) * C2(rep, i) * 2 * C2(rep, j)
        if i == j:
            v += DG[j] * CG[i] * 2 * S(rep, j)
        out.append(Fr(v) / DG[i] * mult)
    return out


Q_, U_, D_ = (3, 2, Fr(1, 6)), (3, 1, Fr(-2, 3)), (3, 1, Fr(1, 3))
L_, E_ = (1, 2, Fr(-1, 2)), (1, 1, Fr(1))
HU, HD = (1, 2, Fr(1, 2)), (1, 2, Fr(-1, 2))
ADJ = {1: (1, 1, Fr(0)), 2: (1, 3, Fr(0)), 3: (8, 1, Fr(0))}
MATTER = [Q_, U_, D_, L_, E_]


def content(model):
    """list of (kind, rep, multiplicity)"""
    f = [("W", r, 3) for r in MATTER]
    if model == "SM":
        return f + [("S", HU, 1)]
    return f + [("S", r, 3) for r in MATTER] + [("W", HU, 1), ("W", HD, 1), ("S", HU, 1), ("S", HD, 1),
                                                  ("W", ADJ[2], 1), ("W", ADJ[3], 1)]


def total(model):
    B, b = pure_gauge()
    B = [row[:] for row in B]; b = b[:]
    for fld in content(model):
        bb, BB = b1(fld), b2(fld)
        for i in range(3):
            b[i] += bb[i]
            for j in range(3):
                B[i][j] += BB[i][j]
    if model == "MSSM":      # gaugino 'Yukawa' terms are part of b_ij in the MSSM (g_j^2 * c)
        # (note: H_d and L have identical gauge quantum numbers, so multiplicities are listed explicitly)
        for r, m in [(x, 3) for x in MATTER] + [(HU, 1), (HD, 1)]:
            for j in (0, 1, 2):
                c = gaugino_coeff(r, j, m)
                for i in range(3):
                    B[i][j] -= c[i]
    yuk = {}
    if model == "SM":
        yuk["t"] = yuk_coeff(Q_, U_, 6); yuk["b"] = yuk_coeff(Q_, D_, 6); yuk["tau"] = yuk_coeff(L_, E_, 2)
    else:
        yuk["t"] = [a + b_ + c for a, b_, c in zip(yuk_coeff(Q_, U_, 6), yuk_coeff(HU, U_, 6), yuk_coeff(HU, Q_, 6))]
        yuk["b"] = [a + b_ + c for a, b_, c in zip(yuk_coeff(Q_, D_, 6), yuk_coeff(HD, D_, 6), yuk_coeff(HD, Q_, 6))]
        yuk["tau"] = [a + b_ + c for a, b_, c in zip(yuk_coeff(L_, E_, 2), yuk_coeff(HD, E_, 2), yuk_coeff(HD, L_, 2))]
    return b, B, yuk


def heavy_terms(sp, tanb, yt, yb, ytau):
    """list of (mass_over_MS, b1[3], b2 g-coefficient rows as callable, yukawa c[3] (already times y^2 or not))
    returned as (m, b1 list, B rows (3x3), cy list in units where couplings are applied later)."""
    sb2 = tanb ** 2 / (1 + tanb ** 2); cb2 = 1 - sb2
    mQ, mU, mD, msf, msl = sp.mQ, sp.mU, sp.mD, sp.msf, (sp.msl if sp.msl > 0 else sp.msf)
    M1, M2, M3, mu, mA = sp.M1, sp.M2, sp.M3, abs(sp.mu), sp.mA
    P = []   # gauge-type states: (mass, field)
    P += [(msf, ("S", r, 2)) for r in (Q_, U_, D_)]
    P += [(mQ, ("S", Q_, 1)), (mU, ("S", U_, 1)), (mD, ("S", D_, 1))]
    P += [(msl, ("S", L_, 3)), (msl, ("S", E_, 3))]
    P += [(mu, ("W", HU, 1)), (mu, ("W", HD, 1)), (mA, ("S", HU, 1))]
    P += [(M2, ("W", ADJ[2], 1)), (M3, ("W", ADJ[3], 1))]
    V = []   # Yukawa-type vertices: (mass, c_i list WITHOUT coupling, coupling label)
    Mg = {0: M1, 1: M2, 2: M3}
    sq = {Q_: [(msf, 2), (mQ, 1)], U_: [(msf, 2), (mU, 1)], D_: [(msf, 2), (mD, 1)], L_: [(msl, 3)], E_: [(msl, 3)]}
    for r, lst in sq.items():
        for (m, mult) in lst:
            for j in (0, 1, 2):
                V.append((max(m, Mg[j]), gaugino_coeff(r, j, mult), ("g", j), 1.0))
    for r, wl, wh in ((HU, sb2, cb2), (HD, cb2, sb2)):
        for j in (0, 1, 2):
            c = gaugino_coeff(r, j, 1)
            V.append((max(mu, Mg[j]), c, ("g", j), wl))
            V.append((max(mu, Mg[j], mA), c, ("g", j), wh))
    V += [(mA, yuk_coeff(Q_, U_, 6), ("y", yt), cb2), (max(mQ, mu), yuk_coeff(HU, U_, 6), ("y", yt), 1.0),
          (max(mU, mu), yuk_coeff(HU, Q_, 6), ("y", yt), 1.0)]
    V += [(mA, yuk_coeff(Q_, D_, 6), ("y", yb), sb2), (max(mQ, mu), yuk_coeff(HD, D_, 6), ("y", yb), 1.0),
          (max(mD, mu), yuk_coeff(HD, Q_, 6), ("y", yb), 1.0)]
    V += [(mA, yuk_coeff(L_, E_, 2), ("y", ytau), sb2), (max(msl, mu), yuk_coeff(HD, E_, 2), ("y", ytau), 1.0),
          (max(msl, mu), yuk_coeff(HD, L_, 2), ("y", ytau), 1.0)]
    return P, V


def delta_alpha_inv(sp, tanb, g, yt, yb, ytau, two_loop=True):
    """alpha_i^-1,MSSM - alpha_i^-1,SM at Q = M_S (masses in units of Q): one-loop logs (+ DR->MS constant),
    and the two-loop logs if two_loop.  g = (g1_GUT, g2, g3)."""
    P, V = heavy_terms(sp, tanb, yt, yb, ytau)
    g2s = [x * x for x in g]
    one = [-CG[i] / (12 * math.pi) * 1.0 for i in range(3)]       # DR -> MS: alpha_DR^-1 = alpha_MS^-1 - C_A/(12 pi)
    two = [0.0, 0.0, 0.0]
    for m, fld in P:
        L = math.log(m)
        bb, BB = b1(fld), b2(fld)
        for i in range(3):
            one[i] += float(bb[i]) / (2 * math.pi) * L
            two[i] += sum(float(BB[i][j]) * g2s[j] for j in range(3)) / (32 * math.pi ** 3) * L
    for m, c, (kind, x), w in V:
        L = math.log(m)
        coup = g2s[x] if kind == "g" else x * x
        for i in range(3):
            two[i] -= w * float(c[i]) * coup / (32 * math.pi ** 3) * L
    return one, (two if two_loop else [0.0, 0.0, 0.0])
