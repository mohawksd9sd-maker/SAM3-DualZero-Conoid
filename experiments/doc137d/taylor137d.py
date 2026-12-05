"""Doc 137d: exact Taylor-mode derivatives of Hitchin's map Theta(phi) = *_phi phi up to third order.
Theta(phi) = det(B)^{4/9} * C(B^{-1}, B^{-1}, B^{-1}, phi), B_ij = (1/144) eps(phi_i, phi_j, phi) cubic in phi,
so along phi0 + t v every factor is a finite power series; coefficients are exact up to round-off. Originator: Shawn Dykes."""
import math
import numpy as np
import g2alg as A

E = A.eps7


def _B(P, Q, R):
    return np.einsum('iab,jcd,efg,abcdefg->ij', P, Q, R, E(), optimize=True) / 144.0


def _C(M1, M2, M3, F):
    """(1/6) eps_{ijk....} M1^{ia} M2^{jb} M3^{kc} F_abc -> 4-form (compressed)"""
    T = np.einsum('ia,jb,kc,abc->ijk', M1, M2, M3, F, optimize=True)
    S = np.einsum('ijk,ijklmno->lmno', T, E(), optimize=True) / 6.0
    return A.compress(S, 4)


def series(phi0, v, order=3):
    P0, V = A.full(phi0, 3), A.full(v, 3)
    Bk = [_B(P0, P0, P0)]
    if order >= 1: Bk.append(_B(V, P0, P0) + _B(P0, V, P0) + _B(P0, P0, V))
    if order >= 2: Bk.append(_B(V, V, P0) + _B(V, P0, V) + _B(P0, V, V))
    if order >= 3: Bk.append(_B(V, V, V))
    while len(Bk) < 4: Bk.append(np.zeros((7, 7)))
    B0i = np.linalg.inv(Bk[0]); X = [None] + [B0i @ Bk[k] for k in (1, 2, 3)]
    L = [math.log(np.linalg.det(Bk[0])), np.trace(X[1]), np.trace(X[2]) - np.trace(X[1] @ X[1]) / 2,
         np.trace(X[3]) - np.trace(X[1] @ X[2]) + np.trace(X[1] @ X[1] @ X[1]) / 3]
    a = 4.0 / 9.0; l1, l2, l3 = (a * L[1], a * L[2], a * L[3]); e0 = math.exp(a * L[0])
    s = [e0, e0 * l1, e0 * (l2 + l1 ** 2 / 2), e0 * (l3 + l1 * l2 + l1 ** 3 / 6)]
    Bi = [B0i, -X[1] @ B0i, (-X[2] + X[1] @ X[1]) @ B0i, (-X[3] + X[1] @ X[2] + X[2] @ X[1] - X[1] @ X[1] @ X[1]) @ B0i]
    F = [P0, V]
    C = [np.zeros(35) for _ in range(4)]
    for i in range(4):
        for j in range(4 - i):
            for k in range(4 - i - j):
                for m in range(2):
                    n = i + j + k + m
                    if n <= order: C[n] = C[n] + _C(Bi[i], Bi[j], Bi[k], F[m])
    out = [np.zeros(35) for _ in range(order + 1)]
    for p in range(order + 1):
        for q in range(order + 1 - p):
            out[p + q] = out[p + q] + s[p] * C[q]
    return out


def derivs_exact(phi0):
    n = len(phi0); I = np.eye(n)
    f0 = series(phi0, I[0], 0)[0]
    c1 = {}; c2 = {}
    for a in range(n):
        sa = series(phi0, I[a], 2); c1[a] = sa[1]; c2[(a, a)] = sa[2]
    D1 = np.array([c1[a] for a in range(n)]).T
    H = np.zeros((35, n, n))
    for a in range(n):
        H[:, a, a] = 2 * c2[(a, a)]
    for a in range(n):
        for b in range(a + 1, n):
            q = series(phi0, I[a] + I[b], 2)[2]
            H[:, a, b] = H[:, b, a] = q - c2[(a, a)] - c2[(b, b)]
    return f0, D1, H


def d3_exact(phi0, v):
    return 6.0 * series(phi0, v, 3)[3]
