"""Doc 119, part C: symmetry reduction of the IIA brane configurations, i.e. what dimension the circle-invariant M-theory
PDE really has.  Affine conformal group of C^3 preserving the SU(3)-structure up to scale: su(3) + C^3 translations + dilation
(the torsion-free G2 equations are scale covariant).  For a configuration of affine special Lagrangian 3-planes we compute the
stabiliser algebra and its generic orbit dimension in R^6; cohomogeneity = 6 - orbit dim = dimension of the reduced PDE.
Also: toy chiral count on T^2 x T^2 x T^2 (doc 118 stacks), tuned versus displaced."""
import itertools, math
import numpy as np
from scipy.linalg import null_space
from fractions import Fraction
def E(i, j): M = np.zeros((3, 3), complex); M[i, j] = 1; return M
SU3 = [E(i, j) - E(j, i) for i in range(3) for j in range(i + 1, 3)] + [1j * (E(i, j) + E(j, i)) for i in range(3) for j in range(i + 1, 3)] \
      + [1j * np.diag([1, -1, 0]), 1j * np.diag([0, 1, -1])]
def real6(A): return np.block([[A.real, -A.imag], [A.imag, A.real]])
GENS = [(real6(A), np.zeros(6)) for A in SU3] + [(np.zeros((6, 6)), e) for e in np.eye(6)] + [(np.eye(6), np.zeros(6))]
def plane(U, c=None):
    """affine 3-plane c + U.R^3 (U complex 3x3); returns (c, W) with W real 6x3 orthonormal."""
    W = np.vstack([U.real, U.imag]); W = np.linalg.qr(W)[0]; return (np.zeros(6) if c is None else np.asarray(c, float), W)
def sl_phase(U):
    """Omega|_{U R^3} = det U (times vol); omega| = 0 iff U^T U ... Lagrangian check: Im(U^dagger U) = 0 up to real GL(3)."""
    W = np.vstack([U.real, U.imag]); Jm = np.block([[np.zeros((3, 3)), -np.eye(3)], [np.eye(3), np.zeros((3, 3))]])
    return float(np.abs(W.T @ Jm @ W).max()), complex(np.linalg.det(U) / abs(np.linalg.det(U)))
def stabiliser(planes):
    rows = []
    for c, W in planes:
        Pp = np.eye(6) - W @ W.T
        cols = [np.concatenate([(Pp @ M @ W).ravel(), Pp @ (M @ c + t)]) for M, t in GENS]
        rows.append(np.array(cols).T)
    return null_space(np.vstack(rows), rcond=1e-10)
def cohomogeneity(planes, rng):
    N = stabiliser(planes); od = 0
    for _ in range(5):
        x = rng.normal(size=6)
        V = np.array([sum(N[g, b] * (GENS[g][0] @ x + GENS[g][1]) for g in range(len(GENS))) for b in range(N.shape[1])]) if N.shape[1] else np.zeros((0, 6))
        od = max(od, np.linalg.matrix_rank(V, 1e-9) if len(V) else 0)
    return dict(stabiliser_dim=int(N.shape[1]), generic_orbit_dim=int(od), cohomogeneity=int(6 - od))
def rand_su3(rng):
    Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Q, R = np.linalg.qr(Z); Q = Q @ np.diag(np.diag(R) / abs(np.diag(R)))
    return Q / np.linalg.det(Q) ** (1 / 3)
def configs(rng):
    th = [0, math.pi / 3, 2 * math.pi / 3]
    tuned = [plane(np.exp(1j * t) * np.eye(3)) for t in th]
    v = np.array([0.3, -0.2, 0.5]); moved = [plane(np.eye(3), np.r_[0, 0, 0, v])] + tuned[1:]
    v2 = np.array([0.0, 0.0, 0.4]); moved_axis = [plane(np.eye(3), np.r_[0, 0, 0, v2])] + tuned[1:]
    Us = [rand_su3(rng) for _ in range(3)]; conc = [plane(U) for U in Us]
    nonconc = [plane(U, rng.normal(size=6)) for U in Us]
    # doc 118 toy stacks, locally: product of lines at angles atan2(m chi_j, n) in each C_j, chi = (1, 3, 1.5)
    chi = (1.0, 3.0, 1.5); stacks = [[(1, 0), (0, 1), (0, -1)], [(1, 3), (1, -1), (1, 0)], [(2, 3), (1, 0), (1, -1)]]
    def toyU(st): return np.diag([np.exp(1j * math.atan2(m * chi[j], n)) for j, (n, m) in enumerate(st)])
    toy_t = [plane(toyU(st)) for st in stacks]
    toy_m = toy_t[:2] + [plane(toyU(stacks[2]), rng.normal(size=6))]
    allU = dict(tuned=[np.exp(1j * t) * np.eye(3) for t in th], generic_concurrent=Us, toy=[toyU(st) for st in stacks])
    return dict(tuned_symmetric_triple=tuned, displaced_one_brane=moved, displaced_along_axis=moved_axis,
                generic_concurrent=conc, generic_nonconcurrent=nonconc, toy_tuned_triple=toy_t, toy_displaced=toy_m), allU
def lines_meet(d1, x1, d2, x2):
    """intersection points of two closed lines x_i + s d_i on R^2/Z^2 (primitive integer d_i), exact rationals mod 1."""
    det = d1[0] * (-d2[1]) - (-d2[0]) * d1[1]
    if det == 0: return set()
    pts = set(); K = abs(d1[0]) + abs(d1[1]) + abs(d2[0]) + abs(d2[1]) + 2
    for k in itertools.product(range(-K, K + 1), repeat=2):
        r = (x2[0] - x1[0] + k[0], x2[1] - x1[1] + k[1])
        s = Fraction(r[0] * (-d2[1]) - (-d2[0]) * r[1], det)
        if 0 <= s < 1:
            p = (x1[0] + s * d1[0], x1[1] + s * d1[1]); pts.add((p[0] % 1, p[1] % 1))
    return pts
TOY118 = [[(1, 0), (0, 1), (0, -1)], [(1, 3), (1, -1), (1, 0)], [(2, 3), (1, 0), (1, -1)]]
R60 = lambda v: (-v[1], v[0] + v[1])                                       # 60 deg rotation of the hexagonal lattice
HEX = [[(1, 1), (1, 0), (1, 0)]]; HEX += [[R60(v) for v in HEX[0]]]; HEX += [[R60(v) for v in HEX[1]]]
def toy_count(offsets, stacks=TOY118):
    pair = {}
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        per = [lines_meet(stacks[a][j], offsets[a][j], stacks[b][j], offsets[b][j]) for j in range(3)]
        pair[(a, b)] = set(itertools.product(*per))
    allp = set().union(*pair.values()); triple = pair[(0, 1)] & pair[(1, 2)] & pair[(2, 0)]
    return dict(pairwise=[len(pair[k]) for k in [(0, 1), (1, 2), (2, 0)]], distinct_points=len(allp), triple_points=len(triple))
def grid_cost(dim, N, fields=35, work_vectors=10):
    n = N ** dim * fields; return dict(dim=dim, N=N, unknowns=int(n), state_GB=round(n * 8 / 1e9, 2), solver_GB=round(n * 8 * work_vectors / 1e9, 1))
def run(seed=1190):
    rng = np.random.default_rng(seed); C, allU = configs(rng)
    out = dict(SL_checks={k: [sl_phase(U) for U in v] for k, v in allU.items()})
    out["SL_checks"] = {k: dict(max_omega=max(a for a, _ in v), phases_real=bool(all(abs(p.imag) < 1e-9 for _, p in v))) for k, v in out["SL_checks"].items()}
    out["cohomogeneity"] = {k: cohomogeneity(v, rng) for k, v in C.items()}
    nonc = [cohomogeneity([plane(rand_su3(rng), rng.normal(size=6)) for _ in range(3)], rng)["stabiliser_dim"] for _ in range(20)]
    out["random_nonconcurrent_max_stabiliser"] = int(max(nonc))
    z = Fraction(0); zero = [[(z, z)] * 3 for _ in range(3)]
    shift = [[(Fraction(1, 7), Fraction(2, 11)), (Fraction(3, 13), Fraction(1, 5)), (Fraction(2, 9), Fraction(5, 17))]]
    out["toy_tuned"] = toy_count(zero); out["toy_displaced_c"] = toy_count(zero[:2] + shift)
    out["chiral_count"] = dict(tuned=out["toy_tuned"]["triple_points"] * 3, displaced=out["toy_displaced_c"]["distinct_points"] * 1)
    def kahler(Us):
        res = []
        for i, j in [(0, 1), (1, 2), (2, 0)]:
            ang = np.sort(np.mod(np.angle(np.linalg.eigvals(np.linalg.inv(Us[i]) @ Us[j])), np.pi) / np.pi)
            res.append([round(float(x), 4) for x in ang])
        return res
    out["kahler_angles"] = dict(symmetric=kahler(allU["tuned"]), toy=kahler(allU["toy"]))
    # symmetric triple from factorizable branes needs, in every T^2, three lines at mutual angles pi/3 (hexagonal lattice):
    # enumerate wrapping vectors (n, m) on the hexagonal lattice (e1, e2 at 60 deg) with |n|,|m| <= 6 and record the
    # largest per-torus intersection number among triples of lines at mutual angles pi/3
    e1, e2 = np.array([1.0, 0.0]), np.array([0.5, math.sqrt(3) / 2]); best = 0
    vecs = [(n, m) for n in range(-6, 7) for m in range(-6, 7) if (n, m) != (0, 0) and math.gcd(abs(n), abs(m)) == 1]
    ang = {v: math.atan2(*(v[0] * e1 + v[1] * e2)[::-1]) % math.pi for v in vecs}
    for u in vecs:
        for v in vecs:
            if abs(((ang[v] - ang[u]) % math.pi) - math.pi / 3) > 1e-9: continue
            for w in vecs:
                if abs(((ang[w] - ang[v]) % math.pi) - math.pi / 3) > 1e-9: continue
                best = max(best, min(abs(u[0] * v[1] - u[1] * v[0]), abs(v[0] * w[1] - v[1] * w[0]), abs(w[0] * u[1] - w[1] * u[0])))
    out["hexagonal_symmetric_triple_max_min_I_per_torus"] = int(best)
    # hexagonal toy: stacks u, R60 u, R120 u in every T^2 with u = ((1,1),(1,0),(1,0)) -> pairwise Kahler angles all pi/3
    hexU = [np.diag([np.exp(1j * math.atan2(*(v[0] * e1 + v[1] * e2)[::-1])) for v in st]) for st in HEX]
    out["hex_toy"] = dict(stacks=HEX, I=[int(np.prod([a[0] * b[1] - a[1] * b[0] for a, b in zip(HEX[i], HEX[j])])) for i, j in [(0, 1), (1, 2), (2, 0)]],
                          tuned=toy_count(zero, HEX), displaced=toy_count(zero[:2] + shift, HEX), kahler_angles=kahler(hexU),
                          SL=[sl_phase(U)[0] for U in hexU], phases_mod_pi=[round(float(np.angle(sl_phase(U)[1]) % math.pi), 6) for U in hexU],
                          cohomogeneity_tuned=cohomogeneity([plane(U) for U in hexU], rng))
    # Z3 symmetry of the hexagonal toy: the lattice rotation R60^2 in all three tori maps stack k -> k+2 (cyclic)
    out["grid_costs"] = [grid_cost(2, N) for N in (128, 256, 512)] + [grid_cost(3, 128)] + [grid_cost(5, N) for N in (32, 64, 128)]
    return out
if __name__ == "__main__":
    import json; print(json.dumps(run(), indent=1, default=str))
