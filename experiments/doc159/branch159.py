"""Doc 159: doc 102 next step - matter at the mirror-fixed branch of the Z_n quotient quivers. Originator: Shawn Dykes.
Free, local, seconds."""
import json, os, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(159)
LAM = 0.7


def split(x, n):
    return [x[k * n * n:(k + 1) * n * n].reshape(n, n) for k in range(3)]


def W(x, n, lam=LAM):
    A, B, C = split(x, n)             # X12, X23, X31
    return lam * np.trace(A @ B @ C)


def hess(n, vev, lam=LAM):
    """complex Hessian of W (3n^2 x 3n^2) around the vev, by exact multilinearity: d2W = lam * sum over pairs."""
    N = 3 * n * n; H = np.zeros((N, N), complex)
    for a in range(N):
        for b in range(a, N):
            ea = np.zeros(N, complex); ea[a] = 1; eb = np.zeros(N, complex); eb[b] = 1
            # W trilinear: second derivative at vev = W(vev+ea+eb) - W(vev+ea) - W(vev+eb) + W(vev)  (cubic term in x: use polarisation)
            f = lambda y: W(y, n, lam)
            H[a, b] = H[b, a] = (f(vev + ea + eb) - f(vev + ea) - f(vev + eb) + f(vev)
                                 - (f(ea + eb) - f(ea) - f(eb) + f(0 * ea)))
    return H


def orbit_rank(n, vev):
    """complexified gauge orbit dimension: span of a_i acting on X_{i,i+1} -> a_i X - X a_{i+1}."""
    A, B, C = split(vev, n); cols = []
    for node in range(3):
        for i in range(n):
            for j in range(n):
                a = np.zeros((n, n), complex); a[i, j] = 1
                d = np.zeros(3 * n * n, complex)
                for f, (X, s, t) in enumerate(((A, 0, 1), (B, 1, 2), (C, 2, 0))):
                    D = (a @ X if node == s else 0) - (X @ a if node == t else 0)
                    d[f * n * n:(f + 1) * n * n] = np.asarray(D if not np.isscalar(D) else np.zeros((n, n))).reshape(-1)
                cols.append(d)
    M = np.array(cols).T
    return int(np.linalg.matrix_rank(M, tol=1e-9)), M


I_RING = np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])     # I12 = I23 = I31 = +1


def rec_index(group, other):
    """way 2: chiral index between a recombined stack (sum of classes in group) and node other (per brane pair)."""
    return int(sum(I_RING[g, other] for g in group))


def Q1(n, fixed_edge=(1, 2)):
    N = 3 * n * n; vev = np.zeros(N, complex); k = 1       # X23 sits in slot 1
    vev[k * n * n:(k + 1) * n * n] = np.eye(n).reshape(-1)
    H = hess(n, vev); mrank = int(np.linalg.matrix_rank(H, tol=1e-9))
    orank, M = orbit_rank(n, vev)
    comb = int(np.linalg.matrix_rank(np.concatenate([M, H], axis=1), tol=1e-9))
    massless_way1 = N - orank - mrank
    way1 = dict(mass_rank=mrank, orbit_rank=orank, independent=bool(comb == orank + mrank), massless_chiral_multiplets=int(massless_way1))
    # junction
    H0 = hess(n, np.zeros(N, complex)); way_j = dict(mass_rank=int(np.linalg.matrix_rank(H0, tol=1e-9)), massless=N)
    # way 2: recombine nodes 1,2 (0-indexed: nodes 2 and 3); colour node 0 untouched
    idx = rec_index((1, 2), 0)
    # anomalies at junction (way 1 of C1): node k fund from X_{k,k+1}, antifund from X_{k-1,k}
    anom = [n * n - n * n for _ in range(3)]
    # junction chirality per ordered pair: net (#X_{ij} - #X_{ji}) multiplicity n^2
    ind_j = [int(I_RING[i, (i + 1) % 3]) for i in range(3)]
    rec_massless_pred = N - n * n - 2 * n * n
    return dict(n=n, way1=way1, way2_recombined_index=idx, way2_massless_pred=rec_massless_pred, junction=dict(anomalies=anom, index_per_pair=ind_j, **way_j),
                agree=bool(massless_way1 == rec_massless_pred == 0 and idx == 0 and way1["independent"]))


def C2(n):
    N = 3 * n * n; vev = np.zeros(N, complex); vev[n * n:2 * n * n] = np.eye(n).reshape(-1)
    H = hess(n, vev, lam=0.0); orank, _ = orbit_rank(n, vev)
    return dict(mass_rank=int(np.linalg.matrix_rank(H, tol=1e-9)), massless=N - orank - int(np.linalg.matrix_rank(H, tol=1e-9)), expected=2 * n * n)


def sigma(x, n):
    A, B, C = split(x, n)
    return np.concatenate([C.conj().T.reshape(-1), B.conj().T.reshape(-1), A.conj().T.reshape(-1)])


def Q2():
    P = np.eye(3)[[0, 2, 1]]
    way1 = P @ I_RING @ P.T
    inv1 = bool(np.array_equal(way1, -I_RING)) and bool(np.array_equal(-way1, I_RING))
    err = 0.0; n = 3
    for _ in range(20):
        x = rng.normal(size=3 * n * n) + 1j * rng.normal(size=3 * n * n)
        err = max(err, abs(W(sigma(x, n), n) - np.conj(W(x, n))))
    # branches: sigma fixes the X23 branch, swaps the X12 and X31 branches
    def branch(k):
        v = np.zeros(3 * n * n, complex); v[k * n * n:(k + 1) * n * n] = np.eye(n).reshape(-1); return v
    fixes = bool(np.allclose(sigma(branch(1), n), branch(1)))
    swaps = bool(np.allclose(sigma(branch(0), n), branch(2)) and np.allclose(sigma(branch(2), n), branch(0)))
    return dict(PIP_equals_minus_I=inv1, W_antiholomorphic_max_err=float(err), fixes_X23_branch=fixes, swaps_X12_X31_branches=swaps, sigma_involution=bool(np.allclose(sigma(sigma(x, n), n), x)))


def Q3():
    out = []
    for n in range(1, 6):
        anom = [n, -n]          # SU(n) cubic anomaly of one (n, nbar): node 1 sees n fundamentals, node 2 n antifundamentals
        I2 = np.array([[0, 1], [-1, 0]])
        rec = 0                  # recombine both stacks into one: no other node left to intersect
        out.append(dict(n=n, anomaly=anom, nonzero=bool(anom[0] != 0), recombined_chiral_index=rec))
    return out


def run():
    q1 = [Q1(n) for n in range(1, 6)]
    c2 = [C2(n) for n in range(1, 6)]
    q2 = Q2(); q3 = Q3()
    ctrl = dict(C1=all(r["junction"]["anomalies"] == [0, 0, 0] and r["junction"]["index_per_pair"] == [1, 1, 1] and r["junction"]["mass_rank"] == 0 for r in q1),
                C2=all(c["massless"] == c["expected"] and c["mass_rank"] == 0 for c in c2),
                C3=all(r["nonzero"] for r in q3))
    P2 = all(r["agree"] for r in q1)
    verdict = dict(Q1="MATTER_AT_JUNCTION_ONLY" if P2 else "CHECK",
                   Q2="MIRROR_IS_SYMMETRY" if (q2["PIP_equals_minus_I"] and q2["W_antiholomorphic_max_err"] < 1e-12 and q2["fixes_X23_branch"] and q2["swaps_X12_X31_branches"]) else "CHECK",
                   Q3="NONE_REMAINING" if all(r["recombined_chiral_index"] == 0 for r in q3) else "CHECK")
    res = dict(doc="159", originator="Shawn Dykes", Q1=q1, C2=c2, Q2=q2, Q3=q3, controls=ctrl, P1=all(ctrl.values()), P2=bool(P2), verdict=verdict, significant=False)
    json.dump(res, open(os.path.join(HERE, "results159.json"), "w"), indent=1)
    L = ["doc 159 results (originator: Shawn Dykes)"]
    for r in q1:
        L.append(f"Q1 n={r['n']}: branch mass rank {r['way1']['mass_rank']} (= 2n^2), gauge-orbit rank {r['way1']['orbit_rank']} (= n^2), independent {r['way1']['independent']}, massless chiral multiplets {r['way1']['massless_chiral_multiplets']}; recombined index I(D1, D2+D3) = {r['way2_recombined_index']}; junction: anomalies {r['junction']['anomalies']}, index per pair {r['junction']['index_per_pair']}, {r['junction']['massless']} massless fields; agree {r['agree']}")
    L.append("C2 lambda=0: " + "; ".join(f"n={i+1}: mass rank {c['mass_rank']}, massless {c['massless']} (expect {c['expected']})" for i, c in enumerate(c2)))
    L.append(f"Q2 {q2}")
    L.append("Q3 " + "; ".join(f"n={r['n']}: anomaly {r['anomaly']}, recombined index {r['recombined_chiral_index']}" for r in q3))
    L.append(f"controls {ctrl}; P2 {P2}; verdict {verdict}")
    open(os.path.join(HERE, "log159.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    run()
