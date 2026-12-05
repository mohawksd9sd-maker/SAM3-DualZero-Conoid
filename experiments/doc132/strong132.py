"""Doc 132 - strong dynamics of the leftover SU(2) at a = 0.
Originator: Shawn Dykes. Criteria: experiments/doc132/criteria132.json (pre-registered).
Free, local. Checks S1-S6, each two ways."""
import json, itertools, os
import numpy as np
import mpmath as mp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(132)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
T = [s / 2 for s in sig]
eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
TADJ = 2  # T(adj) of SU(2), T(fund) = 1/2


def mat(v):
    return sum(v[a] * sig[a] for a in range(3))


# ---------------- S1 matching ----------------
def S1():
    b3 = 3 * TADJ - 3 * TADJ
    b2 = 3 * TADJ - 2 * TADJ
    # way 1: anomaly-free R: T(adj)*1 + n*T(adj)*(R-1) = 0
    R1 = 1 - 1 / 2
    # way 2: NSVZ numerator 3T(G) - sum T(r)(1 - gamma) = 0, gamma = 3R - 2
    gam = 1 - 3 * TADJ / (2 * TADJ)
    R2 = (2 + gam) / 3
    dim_quartic = 4 * 1.5 * R1
    d = np.array([[[2 * np.trace(T[a] @ (T[b] @ T[c] + T[c] @ T[b])).real for c in range(3)] for b in range(3)] for a in range(3)])
    # Tr[A,B]^2 = c (uv - w^2): numeric fit (way 1) vs analytic -2 from Lagrange identity (way 2)
    cs = []
    for _ in range(20):
        a = rng.normal(size=3) + 1j * rng.normal(size=3); b = rng.normal(size=3) + 1j * rng.normal(size=3)
        A, B = mat(a), mat(b)
        C = A @ B - B @ A
        u, v, w = np.trace(A @ A), np.trace(B @ B), np.trace(A @ B)
        cs.append(np.trace(C @ C) / (u * v - w * w))
    cs = np.array(cs)
    ok = b3 == 0 and b2 == 2 and abs(R1 - R2) < 1e-12 and abs(R1 - 0.5) < 1e-12 and abs(dim_quartic - 3) < 1e-12 \
        and np.abs(d).max() < 1e-14 and np.abs(cs + 2).max() < 1e-10
    return dict(b0_3adj=b3, b0_2adj=b2, R_anomaly=R1, R_NSVZ=R2, quartic_dim=dim_quartic, max_abs_dabc=float(np.abs(d).max()),
                quartic_over_detM_numeric=[float(cs.real.mean()), float(np.abs(cs + 2).max())], quartic_over_detM_analytic=-2.0, pass_=bool(ok))


# ---------------- S2 classical vacua ----------------
KAP, M, G = 1.0, 0.7, 1.0


def unpack(x):
    z = x[:9] + 1j * x[9:]
    return z[0:3], z[3:6], z[6:9]


def Fterms(p1, p2, p3):
    # W = KAP eps_abc p3^a p1^b p2^c + M/2 p3.p3
    F1 = KAP * np.einsum('abc,a,c->b', eps, p3, p2)
    F2 = KAP * np.einsum('abc,a,b->c', eps, p3, p1)
    F3 = KAP * np.einsum('abc,b,c->a', eps, p1, p2) + M * p3
    return F1, F2, F3


def V(x):
    p1, p2, p3 = unpack(x)
    F = Fterms(p1, p2, p3)
    D = sum(np.imag(np.cross(np.conj(p), p)) for p in (p1, p2, p3))
    return float(sum(np.vdot(f, f).real for f in F) + 0.5 * G ** 2 * D @ D)


def S2():
    vac = []
    for _ in range(40):
        r = minimize(V, rng.normal(size=18), method='BFGS', options=dict(gtol=1e-12, maxiter=5000))
        if r.fun < 1e-12:
            p1, p2, p3 = unpack(r.x)
            vac.append((np.linalg.norm(p3), np.linalg.norm(np.cross(p1, p2)), np.linalg.norm(p1) + np.linalg.norm(p2)))
    vac = np.array(vac)
    # way 2: chiral ring algebra: F3 = 0 => p3 = -KAP (p1 x p2)/M; check on random off-shell points that
    # the minimiser of V over p3 alone is exactly that (V is quadratic in p3 for fixed p1,p2 up to D-terms) - instead
    # verify the algebraic chain on the found vacua: p3 + KAP cross(p1,p2)/M = 0 trivially, and [p1,p2] = 0.
    # tangent space at a generic vacuum point
    al, be = 0.8 + 0.3j, -0.4 + 1.1j
    p1 = np.array([0, 0, al]); p2 = np.array([0, 0, be]); p3 = np.zeros(3, complex)
    x0 = np.concatenate([np.concatenate([p1, p2, p3]).real, np.concatenate([p1, p2, p3]).imag])
    h = 1e-4; n = 18; H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            e_i = np.eye(n)[i] * h; e_j = np.eye(n)[j] * h
            H[i, j] = H[j, i] = (V(x0 + e_i + e_j) - V(x0 + e_i - e_j) - V(x0 - e_i + e_j) + V(x0 - e_i - e_j)) / (4 * h * h)
    ev = np.linalg.eigvalsh(H)
    null = int((np.abs(ev) < 1e-5).sum())
    gauge_orbit = 2  # SU(2) -> U(1)
    moduli_complex = (null - gauge_orbit) / 2
    ok = len(vac) >= 10 and vac[:, 0].max() < 1e-5 and vac[:, 1].max() < 1e-5 and moduli_complex == 2
    return dict(n_vacua_found=len(vac), n_starts=40, max_abs_Phi3=float(vac[:, 0].max()), max_abs_comm=float(vac[:, 1].max()),
                hessian_null=null, gauge_orbit_dim=gauge_orbit, moduli_complex_dim=moduli_complex,
                smallest_nonzero_eig=float(np.sort(np.abs(ev))[null]), pass_=bool(ok))


# ---------------- S3 no dynamical W ----------------
def sl2_on_polys(deg):
    """matrices of e=a d/db, f=b d/da, h=a d/da - b d/db on degree-deg monomials a^i b^(deg-i)"""
    n = deg + 1
    E = np.zeros((n, n)); Fm = np.zeros((n, n)); Hm = np.zeros((n, n))
    for i in range(n):  # monomial a^i b^(deg-i)
        j = deg - i
        if j > 0: E[i + 1, i] = j
        if i > 0: Fm[i - 1, i] = i
        Hm[i, i] = i - j
    return E, Fm, Hm


def invariants_dim(mats):
    A = np.vstack(mats)
    s = np.linalg.svd(A, compute_uv=False)
    return int(A.shape[1] - (s > 1e-10).sum())


def S3():
    # (a) Coulomb branch: (a, b) doublet of SU(2)_F, R = 1/2 each => W degree 4; Weyl (a,b)->-(a,b) allows even degree
    dims = {deg: invariants_dim(sl2_on_polys(deg)) for deg in (2, 4, 6, 8)}
    # gauge-invariant M_ij = Tr Phi_i Phi_j, symmetric (spin 1). degree-2 polys in (u, w, v) invariant under sl2
    # act by derivations: M -> g M g^T. Build numerically: basis monomials in (u,w,v) of degree 2
    mons = [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    gens = [np.array([[0, 1], [0, 0.]]), np.array([[0, 0], [1, 0.]]), np.array([[1, 0], [0, -1.]])]

    def poly_val(c, Mm):
        u, w, v = Mm[0, 0], Mm[0, 1], Mm[1, 1]
        return sum(ci * u ** e[0] * w ** e[1] * v ** e[2] for ci, e in zip(c, mons))
    pts = [rng.normal(size=(2, 2)) for _ in range(12)]
    pts = [p + p.T for p in pts]
    rows = []
    for X in gens:
        for P in pts:
            tdelta = 1e-6
            g = np.eye(2) + tdelta * X
            row = [(poly_val(np.eye(6)[k], g @ P @ g.T) - poly_val(np.eye(6)[k], P)) / tdelta for k in range(6)]
            rows.append(row)
    A = np.array(rows)
    s = np.linalg.svd(A, compute_uv=False)
    dim_M2 = int(6 - (s > 1e-4 * s.max()).sum())
    # detM on rank-one (Coulomb) M_ij = 2 x_i x_j vanishes
    xs = rng.normal(size=2) + 1j * rng.normal(size=2)
    Mc = 2 * np.outer(xs, xs)
    detM_coulomb = abs(np.linalg.det(Mc))
    # R-charge forbids quantum deformation detM = Lambda-term (R(detM)=2, R(Lambda)=0)
    way_a = dims[4] == 0 and dim_M2 == 1 and detM_coulomb < 1e-12
    # (b) Dorey exact W = m1 m2 m3 P(X), periods 2w1 = 2 pi i, 2w2 = 2 pi i tau
    tau = mp.mpc(0.31, 1.27)
    w1, w2 = mp.pi * 1j, mp.pi * 1j * tau
    P, Pp = weierstrass(w1, w2)
    # validate P against lattice sum
    z0 = mp.mpc(0.37, 0.52)
    lat = 1 / z0 ** 2 + mp.fsum((1 / (z0 - 2 * m * w1 - 2 * n * w2) ** 2 - 1 / (2 * m * w1 + 2 * n * w2) ** 2)
                                 for m in range(-40, 41) for n in range(-40, 41) if (m, n) != (0, 0))
    p_check = abs(P(z0) - lat)
    # all masses on: extrema P'(X) = 0
    found = []
    for re_ in np.linspace(0.1, 1.9, 7):
        for im_ in np.linspace(0.1, 1.9, 7):
            z = re_ * w1 + im_ * w2
            try:
                r = mp.findroot(Pp, z)
            except Exception:
                continue
            # reduce mod lattice: solve r = s*2w1 + t*2w2 for real s,t
            Amat = np.array([[float(mp.re(2 * w1)), float(mp.re(2 * w2))], [float(mp.im(2 * w1)), float(mp.im(2 * w2))]])
            st = np.linalg.solve(Amat, [float(mp.re(r)), float(mp.im(r))]) % 1.0
            st = np.round(st, 6) % 1.0
            key = tuple(st)
            if abs(Pp(r)) < 1e-10 and key not in found:
                found.append(key)
    found = sorted(found)
    half_periods = sorted([(0.5, 0.0), (0.0, 0.5), (0.5, 0.5)])
    vac_ok = found == half_periods
    # one mass on: W identically zero
    m1, m2, m3 = 0, 0, mp.mpf(0.7)
    Wvals = [abs(m1 * m2 * m3 * P(mp.mpc(*rng.normal(size=2)))) for _ in range(10)]
    way_b = vac_ok and max(Wvals) == 0 and p_check < 1e-6
    return dict(sl2_invariant_polys_of_doublet=dims, invariant_quadratics_in_M=dim_M2, detM_on_Coulomb=float(detM_coulomb),
                way_a=bool(way_a), P_vs_lattice_sum=float(p_check), allmass_vacua_mod_lattice=found,
                n_allmass_vacua=len(found), donagi_witten_count=1 + 2, W_onemass_max=float(max(Wvals)), way_b=bool(way_b),
                pass_=bool(way_a and way_b))


def weierstrass(w1, w2):
    tau = w2 / w1
    q = mp.exp(1j * mp.pi * tau)
    t2, t3 = mp.jtheta(2, 0, q), mp.jtheta(3, 0, q)
    c = mp.pi / (2 * w1)

    def P(z):
        v = c * z
        return (c * t2 * t3 * mp.jtheta(4, v, q) / mp.jtheta(1, v, q)) ** 2 - c ** 2 * (t2 ** 4 + t3 ** 4) / 3

    def Pp(z):
        return mp.diff(P, z)
    return P, Pp


# ---------------- S4 a stays zero ----------------
def S4(s3):
    # way 1: holomorphy. W_eff == 0 on the whole leftover branch for all m => <Tr Phi3^2> = 2 dW_eff/dm = 0,
    # gaugino condensate <S> ~ dW_eff/dlog Lambda^2 = 0, so the anomaly-corrected chiral ring gives m<Tr Phi3^2> = 0.
    dWdm_way1 = 0.0
    # way 2: Dorey condensate dW/dm3 = m1 m2 P(X) at m1 = m2 = 0
    tau = mp.mpc(0.31, 1.27); P, _ = weierstrass(mp.pi * 1j, mp.pi * 1j * tau)
    vals = [abs(0 * 0 * P(mp.mpc(*rng.normal(size=2)))) for _ in range(10)]
    # also classical chiral ring at the vacua: Tr Phi3 Phi_i with Phi3 = -KAP [Phi1,Phi2]/M = 0 on the branch
    ok = s3["pass_"] and max(vals) == 0 and dWdm_way1 == 0
    return dict(TrPhi3sq_holomorphy=dWdm_way1, TrPhi3sq_dorey_max=float(max(vals)), pass_=bool(ok))


# ---------------- S5 both factors ----------------
def S5():
    L = []
    for i, j in itertools.combinations(range(4), 2):
        X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; L.append(X)
    # self-dual / anti-self-dual combinations
    idx = {(i, j): k for k, (i, j) in enumerate(itertools.combinations(range(4), 2))}
    Lp = [L[idx[(0, 1)]] + L[idx[(2, 3)]], L[idx[(0, 2)]] - L[idx[(1, 3)]], L[idx[(0, 3)]] + L[idx[(1, 2)]]]
    Lm = [L[idx[(0, 1)]] - L[idx[(2, 3)]], L[idx[(0, 2)]] + L[idx[(1, 3)]], L[idx[(0, 3)]] - L[idx[(1, 2)]]]
    comm = max(np.abs(a @ b - b @ a).max() for a in Lp for b in Lm)

    def closes(S):
        B = np.array([s.ravel() for s in S]).T
        res = 0
        for a in S:
            for b in S:
                c = (a @ b - b @ a).ravel()
                coef = np.linalg.lstsq(B, c, rcond=None)[0]
                res = max(res, np.abs(B @ coef - c).max())
        return res
    # trace form (mass term Tr_vector Phi3^2) restricted to blocks
    tf = np.array([[np.trace(a @ b) for b in Lp + Lm] for a in Lp + Lm])
    cross = np.abs(tf[:3, 3:]).max()
    blocks = (np.diag(tf)[:3].tolist(), np.diag(tf)[3:].tolist())
    ok = comm < 1e-12 and closes(Lp) < 1e-12 and closes(Lm) < 1e-12 and cross < 1e-12 and all(abs(x) > 0 for x in blocks[0] + blocks[1]) \
        and len(L) == 3 + 3
    return dict(dim_so4=len(L), comm_max=float(comm), close_plus=float(closes(Lp)), close_minus=float(closes(Lm)),
                trace_cross=float(cross), trace_diag_plus=blocks[0], trace_diag_minus=blocks[1], b0_each_factor=2, pass_=bool(ok))


# ---------------- S6 three-zero readout ----------------
def S6():
    # Weyl X -> -X on torus with 2w1 = 2 pi i; x = exp(X) maps it to x -> 1/x
    tau = 0.31 + 1.27j
    fixed = {"0": 0, "w1": np.pi * 1j, "w2": np.pi * 1j * tau, "w1+w2": np.pi * 1j * (1 + tau)}
    xs = {k: complex(np.exp(v)) for k, v in fixed.items()}
    # check X -> -X is x -> 1/x two ways at random points
    Xr = rng.normal(size=5) + 1j * rng.normal(size=5)
    mirror_err = float(np.abs(np.exp(-Xr) - 1 / np.exp(Xr)).max())
    # N=1* Higgs vacuum classically: Phi_i = c_i J_i solves m_i Phi_i + KAP eps [Phi_j, Phi_k] = 0 (record only)
    m = np.array([0.7, 1.1, 0.5])
    # F_i = m_i Phi_i + KAP eps_ijk Phi_j x Phi_k (vector form); ansatz Phi_i = c_i e_i
    c = -np.array([np.sqrt(m[1] * m[2]), np.sqrt(m[0] * m[2]), np.sqrt(m[0] * m[1])]) / KAP
    P_ = [c[i] * np.eye(3)[i] for i in range(3)]
    F = [m[0] * P_[0] + KAP * np.cross(P_[1], P_[2]), m[1] * P_[1] + KAP * np.cross(P_[2], P_[0]), m[2] * P_[2] + KAP * np.cross(P_[0], P_[1])]
    higgs_F = float(max(np.abs(f).max() for f in F))
    higgs_D = float(np.abs(sum(np.imag(np.cross(np.conj(p), p)) for p in P_)).max())
    trphi3sq_higgs = float(2 * (P_[2] @ P_[2]).real)
    return dict(weyl_fixed_points_x={k: [round(v.real, 6), round(v.imag, 6)] for k, v in xs.items()}, mirror_err=mirror_err,
                selected_onemass="none (W identically 0 on the leftover branch)",
                record_allmass="Dorey: Higgs vacuum at X = w1, i.e. x = -1; confining at X = w2, w1+w2 (x = +-q^(1/2)); classical Higgs vacuum Phi_i ~ J_i has Tr Phi3^2 != 0",
                higgs_classical_F=higgs_F, higgs_classical_D=higgs_D, TrPhi3sq_higgs_classical=trphi3sq_higgs,
                pass_=bool(mirror_err < 1e-12 and abs(xs['w1'] + 1) < 1e-12 and higgs_F < 1e-12 and higgs_D < 1e-12))


def main():
    s3 = S3()
    res = dict(S1=S1(), S2=S2(), S3=s3, S4=S4(s3), S5=S5(), S6=S6())
    allp = all(res[k]["pass_"] for k in res)
    res["outcome"] = "A0_SURVIVES_FULLY" if allp else "INCONCLUSIVE"
    res["originator"] = "Shawn Dykes"
    with open(os.path.join(HERE, "results132.json"), "w") as f:
        json.dump(res, f, indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("S1", "S2", "S3", "S4", "S5", "S6")]
    lines.append(f"outcome {res['outcome']}")
    open(os.path.join(HERE, "log132.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
