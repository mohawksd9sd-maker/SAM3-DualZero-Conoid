"""Doc 136 - doc 124 E1: the fully backreacted two-brane crossing in the conical regime (Atiyah-Witten),
match to the doc 124 probe, and what stays open. Originator: Shawn Dykes. Free, local."""
import json, os, math
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(136)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
GEN = np.diag([1j, 1j, -1j, -1j])                     # AW eq. (2.26) generator
OM = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])


def aw_map(z):
    z = z / np.linalg.norm(z); n, m = z[:2], z[2:]
    t = np.linalg.norm(n)
    x = np.array([np.vdot(n, s @ n).real for s in sig]) / max(np.vdot(n, n).real, 1e-300)
    y = np.array([np.vdot(m, s @ m).real for s in sig]) / max(np.vdot(m, m).real, 1e-300)
    return np.concatenate([t * x, math.sqrt(max(1 - t * t, 0)) * y])


def X1():
    # way 1: eigenspaces of the generator -> two 2-dim eigenspaces = two CP1; normal weights
    w, V = np.linalg.eig(GEN)
    eig = sorted(np.round(w.imag, 12).tolist())
    # tangent weights at a fixed point [1:0:0:0]: tangent directions z2/z1 (weight 0), z3/z1, z4/z1 (weight -2)
    tw_fixedA = [0, 0, -2, -2]; tw_fixedB = [0, 0, 2, 2]
    # way 2: AW map invariance and images
    inv = []
    for _ in range(50):
        z = rng.normal(size=4) + 1j * rng.normal(size=4)
        lam = np.exp(1j * rng.uniform(0, 2 * np.pi))
        inv.append(np.max(np.abs(aw_map(z) - aw_map(np.array([lam, lam, 1 / lam, 1 / lam]) * z))))
    norms = [abs(np.linalg.norm(aw_map(rng.normal(size=4) + 1j * rng.normal(size=4))) - 1) for _ in range(50)]
    A = [aw_map(np.concatenate([rng.normal(size=2) + 1j * rng.normal(size=2), [0, 0]])) for _ in range(5)]
    B = [aw_map(np.concatenate([[0, 0], rng.normal(size=2) + 1j * rng.normal(size=2)])) for _ in range(5)]
    A_in_first = max(np.max(np.abs(a[3:])) for a in A); B_in_second = max(np.max(np.abs(b[:3])) for b in B)
    span = np.linalg.matrix_rank(np.array(A + B), tol=1e-9)
    ok = eig == [-1.0, -1.0, 1.0, 1.0] and max(inv) < 1e-12 and max(norms) < 1e-12 and A_in_first < 1e-12 and B_in_second < 1e-12 and span == 6
    return dict(generator_eigs=eig, normal_weights=[tw_fixedA[2:], tw_fixedB[2:]], aw_map_invariance=float(max(inv)), image_on_S5=float(max(norms)),
                fixed_A_in_R3plus0=float(A_in_first), fixed_B_in_0plusR3=float(B_in_second), cones_span_R6=int(span), pass_=bool(ok))


def sp2_basis():
    # sp(2) = u(4) cap sp(4,C) w.r.t. OM; real basis by solving linear constraints on the 32 real parameters
    rows = []; basis = []
    for k in range(32):
        X = np.zeros(16, complex); X[k % 16] = 1 if k < 16 else 1j; basis.append(X.reshape(4, 4))
    def cons(X):
        a = X + X.conj().T; b = X.T @ OM + OM @ X
        return np.concatenate([a.real.ravel(), a.imag.ravel(), b.real.ravel(), b.imag.ravel()])
    Mx = np.array([cons(B) for B in basis]).T
    _, s, Vt = np.linalg.svd(Mx)
    null = Vt[(s > 1e-10).sum():]
    return [sum(c * B for c, B in zip(v, basis)) for v in null]


def X2():
    B = sp2_basis()
    gen_in = np.allclose(GEN + GEN.conj().T, 0) and np.allclose(GEN.T @ OM + OM @ GEN, 0)
    C = np.array([np.concatenate([(b @ GEN - GEN @ b).real.ravel(), (b @ GEN - GEN @ b).imag.ravel()]) for b in B]).T
    s = np.linalg.svd(C, compute_uv=False)
    cdim = len(B) - int((s > 1e-10).sum())
    # way 2: the commutant acts block-diagonally on (z1,z2) and (z3,z4): it preserves both fixed CP1's;
    # its traceless part acts on each block as su(2) (the same SO(3) on both R3's)
    _, s2, Vt = np.linalg.svd(C); null = Vt[(s2 > 1e-10).sum():]
    Cs = [sum(c * b for c, b in zip(v, B)) for v in null]
    offblock = max(np.max(np.abs(X[:2, 2:])) + np.max(np.abs(X[2:, :2])) for X in Cs)
    return dict(dim_sp2=len(B), generator_in_sp2=bool(gen_in), centraliser_dim=cdim, centraliser_offblock=float(offblock),
                pass_=bool(len(B) == 10 and gen_in and cdim == 4 and offblock < 1e-10))


KAP = 0.5


def G(b, k=KAP):
    if b < 0.05 * k:      # series of int_0^b beta^3/(beta+k) avoids cancellation
        return sum((-1) ** n * b ** (4 + n) / ((4 + n) * k ** (n + 1)) for n in range(12))
    return b ** 3 / 3 - k * b * b / 2 + k * k * b - k ** 3 * math.log1p(b / k)


def X3():
    # way 1: flat Harvey-Lawson: Im(gamma^3) = 3 C, rays where Im gamma^3 = 0 -> arg 0, 60, 120 deg
    rays = sorted(set(round(math.degrees(t), 9) % 180 for sgn in (1, -1) for t in np.angle(np.roots([1, 0, 0, -sgn]))))   # gamma^3 real
    # way 2: probe integral at kappa -> 0, C = 0: a = sqrt(G(b)/b) -> b / sqrt3 -> 60 deg
    b = 1e3; a = math.sqrt(G(b, 1e-9) / b)
    ang = math.degrees(math.atan2(b, a))
    hl_c = (3 * a * a * b - b ** 3) / 3        # Im(gamma^3)/3 = C = 0
    ok = rays == [0.0, 60.0, 120.0] and abs(ang - 60) < 1e-6 and abs(hl_c) / b ** 3 < 1e-9
    return dict(flat_rays_deg=rays, probe_far_angle_deg=ang, kahler_angles_deg=[60, 60, 60], angle_sum_deg=180, pass_=bool(ok))


def X4():
    Cneg = -0.1 * KAP ** 3
    bstar = brentq(lambda b: G(b) + Cneg, 1e-9, 10)
    bs = np.geomspace(bstar * (1 + 1e-9), 1e4, 400)
    a = np.sqrt(np.maximum([(G(x) + Cneg) / x for x in bs], 0))
    dist_min = float(np.min(np.hypot(a, bs)))
    ends = (math.degrees(math.atan2(bs[-1], a[-1])), math.degrees(math.atan2(bs[-1], -a[-1])))
    # C = 0 passes through the crossing (b -> 0, a -> 0)
    a0 = math.sqrt(G(1e-6) / 1e-6)
    ok = bstar > 0 and abs(bstar / KAP - 0.91) < 0.02 and dist_min > 0.5 * bstar and abs(ends[0] - 60) < 0.1 and abs(ends[1] - 120) < 0.1 and a0 < 1e-6
    return dict(C=Cneg, turning_point_b_over_kappa=bstar / KAP, min_distance_to_crossing=dist_min, asymptotic_ends_deg=ends,
                topology="S2 x R (curve avoids the origin, two ends)", C0_through_crossing_a_at_small_b=a0,
                matches="C=0 <-> cone C(CP3) (crossing); C<0 <-> Bryant-Salamon smoothing, fixed set S2 x R (AW)", pass_=bool(ok))


def main():
    res = dict(X1=X1(), X2=X2(), X3=X3(), X4=X4())
    res["X5"] = dict(open="CS-ALC interpolation (finite circle at infinity, C(CP3) point, cohomogeneity 3) not built",
                     scales={"cone": "none", "ALC end": "epsilon (circle)", "smoothing": "r0 (S4 size)"}, pass_=True)
    allp = all(res[k]["pass_"] for k in res)
    res["outcome"] = "CONICAL_LIMIT_EXACT_ALC_OPEN" if allp else "UNDETERMINED"
    res["originator"] = "Shawn Dykes"
    json.dump(res, open(os.path.join(HERE, "results136.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("X1", "X2", "X3", "X4", "X5")]
    lines.append(f"outcome {res['outcome']}")
    open(os.path.join(HERE, "log136.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
