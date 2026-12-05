"""Doc 137e way 2: the t^N coefficient of Theta along the expansion path recomputed pointwise in mpmath (high precision)
by central finite differences in t (no power-series code, no numpy einsum), and left-null pairings from an mpmath SVD.
Originator: Shawn Dykes. Criteria: criteria137e.json (commit 308f18e)."""
import itertools
import mpmath as mp
import numpy as np
import g2alg as A

E7 = A.E7
TRI = list(itertools.combinations(range(7), 3)); QUAD = list(itertools.combinations(range(7), 4))
PAIRS2 = list(itertools.combinations(range(7), 2))


def _perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s


# complement data: for each sorted 4-set Q, the sorted 3-set T = complement and sign of (T, Q)
COMP = []
for Q in QUAD:
    T = tuple(i for i in range(7) if i not in Q); COMP.append((T, _perm_sign(T + Q)))
# 2-form wedge 2-form -> 4-form: for each 4-set, splittings into ordered pairs
W22 = []
for Q in QUAD:
    terms = []
    for P1 in itertools.combinations(Q, 2):
        P2 = tuple(i for i in Q if i not in P1); terms.append((P1, P2, _perm_sign(P1 + P2)))
    W22.append(terms)


def _phi_get(phi, a, b, c):
    """component phi_abc of the 3-form (compressed in E7 basis), antisymmetric"""
    if a == b or b == c or a == c: return 0
    t = (a, b, c); s = _perm_sign(t); return s * phi[E7.idx[3][tuple(sorted(t))]]


def theta_mp(phi):
    """Theta(phi) = det(B)^{4/9} * (B^{-1} raised phi, Hodge-dualised), phi a list of 35 mpc; returns 35 mpc"""
    alpha = []
    for i in range(7):
        alpha.append({P: _phi_get(phi, i, P[0], P[1]) for P in PAIRS2})
    Bm = mp.matrix(7, 7)
    for i in range(7):
        for j in range(i, 7):
            beta = []
            for terms in W22:
                acc = mp.mpc(0)
                for P1, P2, s in terms: acc += s * alpha[i][P1] * alpha[j][P2]
                beta.append(acc)
            # beta (4-form) wedge phi (3-form) -> coefficient of e^{0123456}
            tot = mp.mpc(0)
            for qi, (T, s) in enumerate(COMP):
                tot += s * beta[qi] * phi[E7.idx[3][T]]
            Bm[i, j] = Bm[j, i] = tot / 6
    det = mp.det(Bm); Mi = mp.inverse(Bm)
    T3 = {}
    for (i, j, k) in TRI:
        acc = mp.mpc(0)
        for ai, (a, b, c) in enumerate(TRI):
            f = phi[ai]
            if f == 0: continue
            m = [[Mi[i, a], Mi[i, b], Mi[i, c]], [Mi[j, a], Mi[j, b], Mi[j, c]], [Mi[k, a], Mi[k, b], Mi[k, c]]]
            dt = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                  + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
            acc += f * dt
        T3[(i, j, k)] = acc
    pref = mp.exp(mp.mpf(4) / 9 * mp.log(det))
    return [pref * s * T3[T] for (T, s) in COMP]


STENCIL = {2: ([-1, 0, 1], [1, -2, 1], 1), 3: ([-2, -1, 0, 1, 2], [-1, 2, 0, -2, 1], 2),
           4: ([-2, -1, 0, 1, 2], [1, -4, 6, -4, 1], 1), 5: ([-3, -2, -1, 0, 1, 2, 3], [-1, 4, -5, 0, 5, -4, 1], 2)}


def coef_fd(phis, N, h=mp.mpf("1e-12"), dps=70):
    """t^N coefficient of Theta(sum_k t^k phis[k]) by a central finite-difference stencil in t, in mpmath"""
    with mp.workdps(dps):
        P = [[mp.mpc(complex(x)) for x in p] for p in phis]
        pts, w, den = STENCIL[N]; acc = [mp.mpc(0)] * 35
        for m, wm in zip(pts, w):
            if wm == 0: continue
            t = m * h
            phi = [sum(P[k][i] * t ** k for k in range(len(P))) for i in range(35)]
            th = theta_mp(phi)
            acc = [a + wm * x for a, x in zip(acc, th)]
        fac = mp.factorial(N) * den * h ** N
        return np.array([complex(a / fac) for a in acc])


def leftnull_pairing(M, rhs, dps=30, rel=1e-9):
    """|| U_null^H rhs || / ||rhs|| with U from an mpmath complex SVD of M"""
    with mp.workdps(dps):
        Mm = mp.matrix([[mp.mpc(complex(x)) for x in row] for row in M])
        U, S, V = mp.svd_c(Mm)
        sv = [abs(S[i]) for i in range(min(M.shape))]
        smax = max(sv); rk = sum(1 for x in sv if x > rel * smax)
        r = [mp.mpc(complex(x)) for x in rhs]; nr = mp.sqrt(sum(abs(x) ** 2 for x in r))
        if nr == 0: return 0.0
        # residual of r after projection onto the range of M (first rk left singular vectors) = left-null component
        res = list(r)
        for col in range(rk):
            pr = sum(mp.conj(U[i, col]) * r[i] for i in range(M.shape[0]))
            res = [x - pr * U[i, col] for i, x in enumerate(res)]
        tot = sum(abs(x) ** 2 for x in res)
        return float(mp.sqrt(tot) / nr)
