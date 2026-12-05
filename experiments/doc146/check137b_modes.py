"""Doc 146 side check (originator: Shawn Dykes): are the doc 137b closed-and-coclosed modes in the kernel of the exact linearisation M(lambda)?"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alllevels146 as AL, numpy as np
R = AL.S2.R
for pq, lam in [((0, 2), 1.0), ((0, 4), 4.0), ((6, 0), 5.0), ((2, 4), 5.0)]:
    op = AL.load_ops(*pq); b, d = op["b"], op["d"]; n1, n2, n3, n4 = (len(b[k]) for k in (1, 2, 3, 4))
    Z = lambda r, c: np.zeros((r, c))
    sysm = np.vstack([np.hstack([d[2], -(lam + 3) * np.eye(n3)]), np.hstack([Z(n4, n2), d[3]]),
                      np.hstack([d[1].conj().T, Z(n1, n3)]), np.hstack([-(lam + 4) * np.eye(n2), d[2].conj().T])])
    S = R.null(sysm); D3, D4, Tp, M = AL.pencil(op)
    for i in range(S.shape[1]):
        x = S[:, i]
        print(pq, lam, "137b-system null", S.shape[1], "| closed:", np.linalg.norm(D3(lam) @ x), "| d Theta' x:", np.linalg.norm(D4(lam) @ Tp @ x) / np.linalg.norm(Tp @ x),
              "| in ker M:", np.linalg.norm(M(lam) @ x))
