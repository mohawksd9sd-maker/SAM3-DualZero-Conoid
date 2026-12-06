"""Doc 158 geometry parts (M1, M2). Originator: Shawn Dykes."""
import math, itertools, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc131")); sys.path.insert(0, os.path.join(HERE, "..", "doc130"))
import joyce131 as J  # noqa


def form_vec(phi):
    return np.array([phi[i, j, k] for (i, j, k) in J.TRIPLES])


def vec_form(v):
    phi = np.zeros((7, 7, 7))
    for c, trip in enumerate(J.TRIPLES):
        for p in itertools.permutations(range(3)):
            s = np.linalg.det(np.eye(3)[list(p)]); idx = [trip[q] for q in p]
            phi[idx[0], idx[1], idx[2]] += s * v[c]
    return phi


def invariant_basis(G):
    P = sum(J.action3(g) for g in G) / len(G)
    U, S, Vt = np.linalg.svd(P); r = int((S > 1e-9).sum())
    inv = U[:, :r]
    slice_vecs = np.stack([form_vec(J.OMEGA.real)] + [form_vec(j) for j in J.JDX], 1)
    # mixed = orthogonal complement of slice forms inside invariant space
    Qs, _ = np.linalg.qr(slice_vecs)
    comp = inv - Qs @ (Qs.T @ inv)
    U2, S2, _ = np.linalg.svd(comp); mixed = U2[:, :int((S2 > 1e-9).sum())]
    return inv, slice_vecs, mixed


def logvol(v):
    h = J.hitchin(vec_form(v)); return math.log(h["vol"]) if h["definite"] else np.nan


def M1a(G, rng):
    inv, sl, mixed = invariant_basis(G)
    grads = []; metric_min = []; c1 = []
    for _ in range(4):
        P0 = rng.uniform(0.6, 1.8); Pv = rng.uniform(0.6, 1.8, 3)
        base = sl @ np.r_[P0, Pv]
        c1.append(abs(J.hitchin(vec_form(base))["vol"] - (P0**4 * np.prod(Pv))**(1 / 3)))
        h = 1e-5
        g = [(logvol(base + h * mixed[:, i]) - logvol(base - h * mixed[:, i])) / (2 * h) for i in range(mixed.shape[1])]
        grads.append(float(np.max(np.abs(g))))
        B = np.concatenate([sl, mixed], 1); n = B.shape[1]; H = np.zeros((n, n)); f0 = logvol(base); hh = 1e-4
        for i in range(n):
            for j in range(i, n):
                ei, ej = B[:, i] * hh, B[:, j] * hh
                H[i, j] = H[j, i] = -3 * (logvol(base + ei + ej) - logvol(base + ei - ej) - logvol(base - ei + ej) + logvol(base - ei - ej)) / (4 * hh * hh)
        metric_min.append(float(np.linalg.eigvalsh(H).min()))
    # way 2b (Hitchin first variation): d log Vol [psi] = <psi, phi>_g / (3 |phi|^2_g) up to normalisation; check <psi_mixed, phi>_g = 0
    ip = []
    for _ in range(4):
        P0 = rng.uniform(0.6, 1.8); Pv = rng.uniform(0.6, 1.8, 3); phi = vec_form(sl @ np.r_[P0, Pv])
        gi = np.linalg.inv(J.hitchin(phi)["g"])
        for i in range(mixed.shape[1]):
            psi = vec_form(mixed[:, i])
            ip.append(abs(np.einsum("ijk,abc,ia,jb,kc->", psi, phi, gi, gi, gi)) / 6)
    inner_max = float(max(ip))
    # way 2: symmetry search
    E = J.E; auts = []
    for M in itertools.product(range(-1, 2), repeat=4):
        A = np.array(M, float).reshape(2, 2)
        if abs(abs(np.linalg.det(A)) - 1) > 1e-9: continue
        R = E @ A @ np.linalg.inv(E)
        if np.allclose(R @ R.T, np.eye(2), atol=1e-9): auts.append(R)
    Gs = [np.round(g, 9) for g in G]
    def in_G(X): return any(np.allclose(X, g, atol=1e-8) for g in G)
    found = None; n_norm = 0
    for a, b, c in itertools.product(auts, repeat=3):
        for s in (1.0, -1.0):
            M = J.block([a, b, c], s)
            if not all(in_G(M @ g @ M.T) for g in G[1:3]): continue
            n_norm += 1
            A3 = J.action3(M)
            if np.allclose(A3 @ sl, sl, atol=1e-9) and np.allclose(A3 @ mixed, -mixed, atol=1e-9):
                found = M; break
        if found is not None: break
    return dict(n_invariant=inv.shape[1], n_mixed=mixed.shape[1], max_mixed_gradient=max(grads), metric_min_eig=min(metric_min),
                C1_slice_vol_err=max(c1), max_inner_product_mixed_phi=inner_max, n_hex_auts=len(auts), symmetry_found=found is not None,
                symmetry=None if found is None else np.round(found, 6).tolist(), normaliser_elements_checked=n_norm)


def fixed_T3_count(M):
    comps = []
    for i in range(3):
        A = np.round(np.linalg.solve(J.E, M[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ J.E)).astype(int) - np.eye(2, dtype=int)
        nz = np.nonzero(np.any(A != 0, axis=0))[0]
        if len(nz) == 0: return None
        col = A[:, nz[0]]; w = col // math.gcd(*[int(x) for x in col])
        coef = [int(round(np.dot(A[:, c], w) / np.dot(w, w))) for c in range(2)]
        comps.append(math.gcd(*coef))
    return int(np.prod(comps)) * (2 if M[6, 6] == -1 else 1)


def M1b(G):
    refl = [g for g in G if np.isclose(np.trace(g), -1) and np.allclose(g @ g, np.eye(7))]
    per = [fixed_T3_count(g) for g in refl]
    # way 2: grid orbit count. Points x in T7 (lattice coords) on a grid of 1/6; fixed T3 components of reflection r: components of Fix(r);
    # Gamma permutes components of the union; count orbits by representative points (generic point on each component).
    def to_lat(M):  # 7x7 action in lattice coordinates
        L = np.zeros((7, 7))
        for i in range(3):
            L[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.round(np.linalg.solve(J.E, M[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ J.E))
        L[6, 6] = M[6, 6]; return L
    Ls = [to_lat(g) for g in G]
    rng = np.random.default_rng(5); comps = []
    for r in refl:
        Lr = to_lat(r)
        # fixed points: (Lr - 1) x = n (integer), x mod 1; sample generic points on the fixed set
        reps = set()
        for n in itertools.product(range(-2, 3), repeat=7):
            if abs(n[6]) > 1: continue
            # solve least-norm; fixed set is affine 3-plane; pick its point plus random tangent direction
            A = Lr - np.eye(7); x, *_ = np.linalg.lstsq(A, np.array(n, float), rcond=None)
            if not np.allclose(A @ x, n, atol=1e-9): continue
            # label component by the class of x modulo lattice + tangent (projection onto range of A)
            key = tuple(np.round((A @ x) % 1, 6))  # placeholder, replaced below
            Pn = np.linalg.pinv(A) @ A
            xn = (Pn @ x) % 1.0
            reps.add(tuple(np.round(xn, 6) % 1.0))
        comps.append((r, reps))
    # distinct components overall up to Gamma: map representative normal coordinates under Gamma
    allc = []
    for r, reps in comps:
        for x in reps: allc.append((r, np.array(x)))
    return dict(n_reflections=len(refl), fixed_T3_per_reflection=per, components_before_identification=sum(per),
                loci_in_quotient_formula=sum(per) // len(refl) if len(set(per)) == 1 else None)


def kahler_angles(U1, U2):
    W = np.linalg.inv(U1) @ U2
    ev = np.linalg.eigvals(W @ W.T)
    return np.sort(np.mod(np.angle(ev) / 2, math.pi))


def M2(G):
    # stack plane unitary matrices: plane k = span of e^{i(alpha_i + k pi/3)} per complex coordinate (doc 131 STACK0)
    Us = [np.diag([np.exp(1j * (a + k * math.pi / 3)) for a in J.STACK0]) for k in range(3)]
    def real_basis(U):
        return np.stack([np.r_[U[:, i].real, U[:, i].imag] for i in range(3)], 1)  # R^6 = (Re z, Im z)
    angles = {f"{j}{k}": kahler_angles(Us[j], Us[k]).round(9).tolist() for j, k in ((0, 1), (1, 2), (0, 2))}
    zero_counts = {kk: int(sum(1 for a in v if min(a, math.pi - a) < 1e-9)) for kk, v in angles.items()}
    # way 1: vertex system. v_jk in L_j (offset p_j) and L_k: normal components vanish. Unknowns: 3 vertices x 6.
    rows = []
    for vi, (j, k) in enumerate(((0, 1), (1, 2), (2, 0))):
        for pl in (j, k):
            B = real_basis(Us[pl]); Nrm = np.linalg.svd(B)[0][:, 3:]  # normal directions
            for c in range(3):
                r = np.zeros(18); r[6 * vi:6 * vi + 6] = Nrm[:, c]; rows.append(r)
    A = np.array(rows); rank = int(np.linalg.matrix_rank(A, tol=1e-9))
    # per-torus interior angle sum (CIM condition): projected triangle in each T2 has sides along the three stack lines
    sums = []
    for i in range(3):
        th = [J.STACK0[i] + k * math.pi / 3 for k in range(3)]
        d = sorted([(th[1] - th[0]) % math.pi, (th[2] - th[1]) % math.pi, (th[0] - th[2]) % math.pi])
        sums.append(round(math.degrees(sum(min(x, math.pi - x) for x in d)), 9))
    # control C2: parallel pair
    ctrl = int(sum(1 for a in kahler_angles(Us[0], Us[0]) if min(a, math.pi - a) < 1e-9))
    # stabiliser of the triangle: vertices at the pairwise intersection points of the planes through Z3 points; with
    # displacement a the triangle in torus i is equilateral with vertices at intersections. Map the oriented set of planes by Gamma.
    # g maps plane k to plane perm(k); triangle (as a set) is preserved iff g permutes the three planes AND fixes the
    # displaced configuration. With the brane displaced (a != 0) only g fixing the displaced plane's position survive.
    def plane_image(g, k):
        B = real_basis(Us[k]); gb = np.zeros((6, 3))
        Mx = g[:6, :6]
        # g acts on R^6 with coordinates (x1,y1,x2,y2,x3,y3); convert basis
        perm = [0, 2, 4, 1, 3, 5]  # (Re z1, Re z2, Re z3, Im z1, Im z2, Im z3) -> interleaved
        Bi = B[perm, :] if False else np.stack([B[[0, 3, 1, 4, 2, 5], c] for c in range(3)], 1)
        gB = Mx @ Bi
        for kk in range(3):
            Bk = np.stack([real_basis(Us[kk])[[0, 3, 1, 4, 2, 5], c] for c in range(3)], 1)
            if np.linalg.matrix_rank(np.concatenate([Bk, gB], 1), tol=1e-9) == 3: return kk
        return None
    perms = [[plane_image(g, k) for k in range(3)] for g in G]
    # with the knob on (brane 0 displaced off the O6/fixed locus), elements are allowed only if they map the displaced
    # brane to itself with its displacement: iota0 reverses the transverse displacement (it fixes plane 0 pointwise and acts as -1 on its normal)
    stab_undisplaced = sum(1 for p in perms if sorted(p) == [0, 1, 2])
    return dict(kahler_angles_deg={k: [round(math.degrees(a), 6) for a in v] for k, v in angles.items()}, zero_angles=zero_counts,
                vertex_system_rank=rank, triangle_moduli=18 - rank, per_torus_angle_sum_deg=sums, C2_parallel_zero_angles=ctrl,
                plane_permutations=perms, n_elements_permuting_planes=stab_undisplaced, b1_S3=0)


def M2c():
    # flat 3-tori spanned by coordinate lattice directions with phi calibration value 1 (unit 3-vectors from basis directions of each T2 and x7)
    phi = J.phi_of(); E = J.E; dirs = []
    for i in range(3):
        for n in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2)):
            v = np.zeros(7); v[2 * i:2 * i + 2] = E @ np.array(n, float); dirs.append(v / np.linalg.norm(v))
    v7 = np.zeros(7); v7[6] = 1; dirs.append(v7)
    cal = 0
    for a, b, c in itertools.combinations(range(len(dirs)), 3):
        A = np.stack([dirs[a], dirs[b], dirs[c]], 1)
        vol = math.sqrt(abs(np.linalg.det(A.T @ A)))
        if vol < 1e-9: continue
        val = np.einsum("ijk,i,j,k->", phi, dirs[a], dirs[b], dirs[c]) / vol
        if abs(abs(val) - 1) < 1e-9: cal += 1
    return dict(flat_associative_T3_found=cal, b1_flat_T3=3, rigid_among_them=0)


def fixed_components_grid(M, N=24):
    """way 2: components of Fix(M) on each T2 by brute force on the 1/N grid, product over tori, x2 for x7 -> -x7."""
    tot = 1
    for i in range(3):
        A = np.round(np.linalg.solve(J.E, M[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ J.E)).astype(int)
        fixed = [np.array([a, b]) / N for a in range(N) for b in range(N)
                 if np.allclose(((A - np.eye(2)) @ np.array([a, b]) / N) - np.round((A - np.eye(2)) @ np.array([a, b]) / N), 0, atol=1e-9)]
        ev, V = np.linalg.eig(A.astype(float)); fdir = np.real(V[:, np.argmin(abs(ev - 1))])
        reps = []
        for x in fixed:
            same = False
            for y in reps:
                d = x - y
                # same component iff d in R*fdir + Z^2: test d - t fdir integer for some t (check a few lattice shifts)
                for n in itertools.product(range(-2, 3), repeat=2):
                    e = d - np.array(n); t = e @ fdir / (fdir @ fdir)
                    if np.allclose(e - t * fdir, 0, atol=1e-7): same = True; break
                if same: break
            if not same: reps.append(x)
        tot *= len(reps)
    return tot * (2 if M[6, 6] == -1 else 1)


def triangle_stabiliser(G, a=(0.13, 0.07, 0.11)):
    """vertices of the displaced triangle (brane 0 offset a_i normal to its line in torus i; branes 1, 2 through 0)."""
    verts = []
    for i in range(3):
        th = [J.STACK0[i] + k * math.pi / 3 for k in range(3)]
        d = [np.array([math.cos(t), math.sin(t)]) for t in th]; n0 = np.array([-d[0][1], d[0][0]])
        p0 = a[i] * n0
        def meet(p, u, q, v):
            s = np.linalg.solve(np.stack([u, -v], 1), q - p); return p + s[0] * u
        verts.append([meet(p0, d[0], np.zeros(2), d[1]), meet(p0, d[0], np.zeros(2), d[2]), np.zeros(2)])
    V = [np.concatenate([verts[i][v] for i in range(3)] + [np.zeros(1)]) for v in range(3)]
    stab = 0
    for g in G:
        im = [g @ v for v in V]
        if all(any(np.allclose(x, y, atol=1e-9) for y in V) for x in im): stab += 1
    return stab
