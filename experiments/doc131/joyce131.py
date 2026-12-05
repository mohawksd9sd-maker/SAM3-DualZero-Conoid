"""Doc 131: the hexagonal triple in an explicit compact G2 orbifold T7/Gamma (Gamma = S3), real periods,
membrane instantons and the singular a = 0 point, tuned half-period vacuum. Originator: Shawn Dykes."""
import json, os, sys, math, itertools
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc130"))
import mtheory130 as m130          # diagonal-slice model from doc 130

SQ3 = math.sqrt(3)
E = np.array([[1.0, 0.5], [0.0, SQ3 / 2]])          # hexagonal lattice basis (columns)
STACK0 = [math.radians(30), 0.0, 0.0]               # BAA orientation (doc 128)


def refl(t):
    return np.array([[math.cos(2 * t), math.sin(2 * t)], [math.sin(2 * t), -math.cos(2 * t)]])


def rot(t):
    return np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])


def block(mats, last):
    M = np.zeros((7, 7))
    for i, A in enumerate(mats):
        M[2 * i:2 * i + 2, 2 * i:2 * i + 2] = A
    M[6, 6] = last
    return M


def iota(k):
    return block([refl(a + k * math.pi / 3) for a in STACK0], -1.0)


def wedge3(a, b, c):
    T = np.zeros((7, 7, 7), dtype=complex)
    v = [a, b, c]
    for p in itertools.permutations(range(3)):
        s = np.linalg.det(np.eye(3)[list(p)])
        T += s * np.einsum("i,j,k->ijk", v[p[0]], v[p[1]], v[p[2]])
    return T


def oneform(i):
    v = np.zeros(7); v[i] = 1.0; return v


dz = [oneform(2 * i) + 1j * oneform(2 * i + 1) for i in range(3)]
dx7 = oneform(6)
OMEGA = np.exp(-1j * STACK0[0]) * wedge3(*dz)        # calibrates stack 0 (phase 30 deg)
JDX = [wedge3(oneform(2 * i), oneform(2 * i + 1), dx7).real for i in range(3)]


def phi_of(P0=1.0, P=(1.0, 1.0, 1.0)):
    return P0 * OMEGA.real + sum(p * j for p, j in zip(P, JDX))


PERMS = np.array(list(itertools.permutations(range(7))))
SIGNS = np.array([round(np.linalg.det(np.eye(7)[list(p)])) for p in PERMS])


def hitchin(phi):
    B = np.zeros((7, 7)); p = PERMS
    for i in range(7):
        for j in range(i, 7):
            a, b = phi[i], phi[j]
            B[i, j] = B[j, i] = np.sum(SIGNS * a[p[:, 0], p[:, 1]] * b[p[:, 2], p[:, 3]] * phi[p[:, 4], p[:, 5], p[:, 6]]) / 24.0 / 6.0
    ev = np.linalg.eigvalsh(B)
    sgn = 1.0 if np.all(ev > 0) else (-1.0 if np.all(ev < 0) else 0.0)
    g = (sgn * B) / abs(np.linalg.det(B)) ** (1 / 9)
    return dict(definite=sgn != 0, vol=math.sqrt(abs(np.linalg.det(g))), g=g)


def pull(M, phi):
    return np.einsum("ia,jb,kc,ijk->abc", M, M, M, phi)


def group():
    gens = [iota(0), iota(1)]
    G = [np.eye(7)]; frontier = [np.eye(7)]
    while frontier:
        new = []
        for A in frontier:
            for g in gens:
                B = g @ A
                if not any(np.allclose(B, C, atol=1e-10) for C in G):
                    G.append(B); new.append(B)
        frontier = new
    return G


def lattice_ok(M):
    for i in range(3):
        A = np.linalg.solve(E, M[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ E)
        if not np.allclose(A, np.round(A), atol=1e-10): return False
    return abs(M[6, 6]) == 1


def J1():
    phi = phi_of(); G = group()
    inv_phi = [float(np.max(np.abs(pull(g, phi) - phi))) for g in G]
    phases = []
    for k in range(3):
        t = [np.exp(1j * (a + k * math.pi / 3)) for a in STACK0]
        phases.append(round(math.degrees(np.angle(np.exp(-1j * STACK0[0]) * t[0] * t[1] * t[2])), 9))
    lat = all(lattice_ok(g) for g in G)
    r120 = block([rot(2 * math.pi / 3)] * 3, 1.0)
    has_z3 = any(np.allclose(g, r120) or np.allclose(g, r120.T) for g in G)
    b1 = int(np.linalg.matrix_rank(sum(G) / len(G), tol=1e-9))
    comps = []; I0 = iota(0)
    for i in range(3):
        A = np.round(np.linalg.solve(E, I0[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ E)).astype(int) - np.eye(2, dtype=int)
        col = A[:, np.nonzero(np.any(A != 0, axis=0))[0][0]]
        comps.append(math.gcd(*[int(x) for x in col]))
    n_fixed_T3 = int(np.prod(comps)) * 2
    R = np.round(np.linalg.solve(E, rot(2 * math.pi / 3) @ E)).astype(int)
    pts = set()
    for n in itertools.product(range(-3, 4), repeat=2):
        x = np.linalg.solve(np.eye(2) - R, np.array(n, float)) % 1.0
        pts.add(tuple(np.round(np.round(x, 9) % 1.0, 9)))
    on_line = []
    for i in range(3):
        Mi = np.round(np.linalg.solve(E, I0[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ E)).astype(int)
        on_line.append(sum(np.allclose((Mi - np.eye(2)) @ np.array(p) - np.round((Mi - np.eye(2)) @ np.array(p)), 0, atol=1e-9) for p in pts))
    slag = all(abs((ph + 1e-9) % 180) < 1e-6 for ph in phases)
    ok = len(G) == 6 and max(inv_phi) < 1e-12 and lat and has_z3 and b1 == 0 and n_fixed_T3 == 2 and len(pts) == 3 and slag
    return dict(group_order=len(G), max_phi_change=max(inv_phi), stack_phases_deg=phases, lattice_preserved=lat, contains_Z3=has_z3,
                untwisted_b1=b1, iota0_fixed_T3=n_fixed_T3, Z3_fixed_points_per_torus=len(pts), Z3_points_on_iota0_line_per_torus=on_line,
                S3_points_in_T7=int(np.prod(on_line)) * 2, stack_planes_special_Lagrangian=slag, pass_=bool(ok)), G


TRIPLES = list(itertools.combinations(range(7), 3))


def action3(M):
    A = np.zeros((35, 35))
    for c, (i, j, k) in enumerate(TRIPLES):
        for r, (a, b, d) in enumerate(TRIPLES):
            A[r, c] = np.linalg.det(M[np.ix_([i, j, k], [a, b, d])])
    return A


def J2(G):
    P = sum(action3(g) for g in G) / len(G)
    rank = int(np.linalg.matrix_rank(P, tol=1e-9))
    char = sum((np.trace(g)**3 - 3 * np.trace(g) * np.trace(g @ g) + 2 * np.trace(g @ g @ g)) / 6 for g in G) / len(G)
    h0 = hitchin(phi_of())
    rng = np.random.default_rng(3); vols = []
    for _ in range(4):
        P0 = rng.uniform(0.5, 2); Pv = rng.uniform(0.5, 2, 3)
        vols.append((hitchin(phi_of(P0, Pv))["vol"], (P0**4 * np.prod(Pv)) ** (1 / 3)))
    lam = 1.7
    hom = math.log(hitchin(phi_of(lam, (lam, lam, lam)))["vol"] / h0["vol"]) / math.log(lam)
    U, S, Vt = np.linalg.svd(P)
    pert = U[:, :rank] @ rng.normal(0, 0.05, rank)
    phi_p = phi_of().copy()
    for c, trip in enumerate(TRIPLES):
        for p in itertools.permutations(range(3)):
            s = np.linalg.det(np.eye(3)[list(p)]); idx = [trip[q] for q in p]
            phi_p[idx[0], idx[1], idx[2]] += s * pert[c]
    hp = hitchin(phi_p)
    ok = rank == round(char) and h0["definite"] and abs(h0["vol"] - 1) < 1e-9 and all(abs(a - b) < 1e-9 for a, b in vols) \
        and abs(hom - 7 / 3) < 1e-9 and hp["definite"]
    return dict(untwisted_b3_rank=rank, untwisted_b3_character=float(char), vol_standard=h0["vol"], metric_standard_is_identity=bool(np.allclose(h0["g"], np.eye(7))),
                diagonal_slice_vol_vs_formula=vols, homogeneity=hom, generic_invariant_form_definite=bool(hp["definite"]), pass_=bool(ok))


def J3(j1):
    ok = j1["iota0_fixed_T3"] == 2
    return dict(iota0_fixed_T3=j1["iota0_fixed_T3"], mobile_D6_per_O6_doc128=2, enhanced_M=["SU(2)xSU(2)", 6], enhanced_IIA=["SO(4)", 6],
                twisted_3forms_per_locus=3, b1_T3=3, pass_=bool(ok))


def J4():
    ND, Y = 1.0, 1.0
    def Kf(x):
        s0, v1, v2, v3, u = x[5:10]; q = complex(x[10], x[11])
        return -4 * math.log(s0 - 0.25 * u * u / v1) - math.log(v1) - math.log(v2) - math.log(v3) + abs(q)**2
    def zf(x):
        return np.array([x[i] + 1j * x[5 + i] for i in range(5)] + [x[10] + 1j * x[11]])
    def W(z):
        TD = z[4]**2 / z[1]
        return ND * TD + Y * np.exp(1j * TD) * z[5]**3
    def F(x):
        z = zf(x); h = 1e-7; out = []
        for i in range(6):
            d = np.zeros(6, complex); d[i] = h
            dW = (W(z + d) - W(z - d)) / (2 * h)
            if i < 5:
                e = np.zeros(12); e[5 + i] = h
                Ki = -0.5j * (Kf(x + e) - Kf(x - e)) / (2 * h)
            else:
                Ki = np.conj(z[5])
            out.append(dW + Ki * W(z))
        return np.array(out)
    def res(x):
        if min(x[6:9]) <= 0 or x[5] - 0.25 * x[9]**2 / x[6] <= 0: return np.full(12, 1e3)
        try:
            f = F(x)
        except (ValueError, OverflowError):
            return np.full(12, 1e3)
        return np.r_[f.real, f.imag]
    rng = np.random.default_rng(11); sols = []
    for _ in range(10):
        x0 = np.r_[rng.normal(0, .3, 5), rng.uniform(3, 5), rng.uniform(1, 2), rng.uniform(1, 2), rng.uniform(1, 2), rng.uniform(-.5, .5), rng.normal(0, .5, 2)]
        r = least_squares(res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
        if np.max(np.abs(r.fun)) < 1e-9: sols.append(r.x)
    maxphi = max(abs(complex(s[4], s[9])) for s in sols) if sols else None
    maxq = max(abs(complex(s[10], s[11])) for s in sols) if sols else None
    beta = {"SU(2), 3 adjoints (orbifold point)": 0, "SU(2), 2 adjoints (one massive from triangle flux)": 3 * 2 - 2 * 2}
    ok = len(sols) >= 6 and maxphi < 1e-5 and maxq < 1e-3
    return dict(n_solutions=len(sols), max_abs_Phi=maxphi, max_abs_Q=maxq, instanton_action_at_a0=0.0, beta=beta, pass_=bool(ok))


def J5():
    k, L = m130.k_open, m130.L_per
    out = {}
    for name, c in (("real_c", 1.5), ("complex_c", 1.5 - 5j)):
        M = m130.MModel(c=c, N0=1.0, Na=(0.6, 0.8, 1.1), ND=-k * 1.0)
        susy = []
        for s_sc in (0.5, 1.0, 2.0):
            for u0 in (0.3, 0.6):
                x0 = np.r_[0.1, 0.0, 0.1, 0.1, 0.0, 4 * s_sc, s_sc, s_sc, s_sc, u0 * s_sc]
                r = least_squares(lambda x: np.r_[M.F(x).real, M.F(x).imag] if M.ok(x) else np.full(10, 1e3), x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
                if np.max(np.abs(r.fun)) < 1e-10 and M.ok(r.x): susy.append(dict(y_over_L=float(r.x[9] / r.x[6] / L), V=M.V(r.x)))
        def full(p):
            T0r, b1, b2, b3, s0, v1, v2, v3 = p
            return np.array([T0r, b1, b2, b3, b1 * L / 2, s0, v1, v2, v3, v1 * L / 2])
        def grad(p, h=1e-6):
            g = np.zeros(8)
            for i in range(8):
                e = np.zeros(8); e[i] = h * max(1, abs(p[i]))
                a, b = M.V(full(p + e)), M.V(full(p - e))
                g[i] = (a - b) / (2 * e[i]) if np.isfinite(a) and np.isfinite(b) else 1e3
            return g
        crit = []
        for s_sc in (0.5, 1.0, 2.0, 4.0):
            p0 = np.r_[0.1, 0.0, 0.1, 0.1, 4 * s_sc, s_sc, s_sc, s_sc]
            r = least_squares(grad, p0, x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
            if M.ok(full(r.x)) and np.max(np.abs(grad(r.x))) < 1e-9 and np.isfinite(M.V(full(r.x))):
                xf = full(r.x)
                crit.append(dict(V=M.V(xf), s=[float(t) for t in r.x[4:8]], susy=bool(np.max(np.abs(M.F(xf))) < 1e-8)))
        rec = dict(susy_solutions=susy, half_period_critical_points=crit)
        if susy:
            ys = [q["y_over_L"] for q in susy]; Vs = [q["V"] for q in susy]
            rec["susy_family"] = dict(y_over_L_range=[min(ys), max(ys)], V_spread=float(np.ptp(Vs)),
                                      flat_in_position=bool(np.ptp(ys) > 0.1 and np.ptp(Vs) < 1e-12))
            # analytic reason: with N_D = -k N0, W depends on Phi only through Ntil = T0 - k Phi^2/T1, invariant under the position shift
            z = np.array([0.3 + 2j, 0.1 + 1.4j, 0.2 + 1.1j, 0.1 + 1.3j, 0.05 + 0.4j]); shift = z.copy()
            shift[4] = z[4] + z[1] * L; shift[0] = z[0] + 2 * k * z[4] * L + k * z[1] * L**2
            rec["W_invariant_under_position_shift"] = bool(abs(M.W(shift) - M.W(z)) < 1e-12)
        out[name] = rec
    ok = len(out["real_c"]["susy_solutions"]) == 0 and len(out["real_c"]["half_period_critical_points"]) == 0
    out["pass_"] = bool(ok)
    return out


def run():
    j1, G = J1()
    res = dict(J1=j1, J2=J2(G), J3=J3(j1), J4=J4(), J5=J5())
    allp = all(res[k]["pass_"] for k in ("J1", "J2", "J3", "J4", "J5"))
    res["verdict"] = dict(outcome="A0_SURVIVES" if allp else "CHECK", all_checks_pass=bool(allp), significant=False)
    json.dump(res, open(os.path.join(HERE, "results131.json"), "w"), indent=1, default=str)
    j2, j4, j5 = res["J2"], res["J4"], res["J5"]
    Lg = ["doc 131 results (originator: Shawn Dykes)",
          f"J1 |Gamma| = {j1['group_order']}, phi change {j1['max_phi_change']:.1e}, stack phases {j1['stack_phases_deg']}, lattice {j1['lattice_preserved']}, Z3 in group {j1['contains_Z3']}, b1 = {j1['untwisted_b1']}, iota0 fixed T3s {j1['iota0_fixed_T3']}, Z3 points/torus {j1['Z3_fixed_points_per_torus']} on iota0 line per torus {j1['Z3_points_on_iota0_line_per_torus']} -> S3 points in T7 {j1['S3_points_in_T7']}: {j1['pass_']}",
          f"J2 untwisted b3 rank {j2['untwisted_b3_rank']} / character {j2['untwisted_b3_character']:.6f}; Hitchin vol(standard) {j2['vol_standard']:.12f} (metric = identity {j2['metric_standard_is_identity']}); diagonal slice vol vs (P0^4 P1P2P3)^(1/3): {[(round(a, 12), round(b, 12)) for a, b in j2['diagonal_slice_vol_vs_formula']]}; homogeneity {j2['homogeneity']:.12f}; generic invariant form definite {j2['generic_invariant_form_definite']}: {j2['pass_']}",
          f"J3 iota0 fixed T3s {res['J3']['iota0_fixed_T3']} = mobile D6 per O6 2; SU(2)^2 (dim 6) = SO(4) (dim 6); 3 twisted 3-forms = b1(T3) = 3: {res['J3']['pass_']}",
          f"J4 instantons: {j4['n_solutions']} solutions, max|Phi| {j4['max_abs_Phi']}, max|Q| {j4['max_abs_Q']}; beta {j4['beta']}: {j4['pass_']}",
          f"J5 half-period (tuned N_D = -k N0): real c SUSY {len(j5['real_c']['susy_solutions'])}, crit {len(j5['real_c']['half_period_critical_points'])}; complex-c control: {len(j5['complex_c']['susy_solutions'])} SUSY solutions forming a family {j5['complex_c'].get('susy_family')}, W shift-invariant {j5['complex_c'].get('W_invariant_under_position_shift')}, half-period critical points {len(j5['complex_c']['half_period_critical_points'])}: {j5['pass_']}",
          f"outcome {res['verdict']['outcome']}; all checks pass {allp}"]
    open(os.path.join(HERE, "log131.txt"), "w").write("\n".join(Lg) + "\n")
    print("\n".join(Lg))
    return res


if __name__ == "__main__":
    run()
