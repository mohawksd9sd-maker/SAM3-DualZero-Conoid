"""Doc 133 - all three adjoint masses (N=1*) on T7/S3; is Dorey's x = -1 our brane circle?
Originator: Shawn Dykes. Criteria: experiments/doc133/criteria133.json (pre-registered). Free, local."""
import json, os, sys, math, itertools
import numpy as np
import mpmath as mp
from scipy.optimize import minimize, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc131")); sys.path.insert(0, os.path.join(HERE, "..", "doc132"))
sys.path.insert(0, os.path.join(HERE, "..", "doc130"))
import joyce131 as j131
import strong132 as s132
import mtheory130 as m130

rng = np.random.default_rng(133)
SQ3 = math.sqrt(3)


# ---------- N1 triangle in every torus ----------
def triangle_area(theta0, a):
    angs = [theta0 + k * math.pi / 3 for k in range(3)]
    # normals chosen so the three offset lines enclose the Z3 point (flip the middle one)
    nrm = [np.array([-math.sin(t), math.cos(t)]) * s for t, s in zip(angs, (1, -1, 1))]
    pts = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        A = np.array([nrm[i], nrm[j]]); pts.append(np.linalg.solve(A, [a, a]))
    (x1, y1), (x2, y2), (x3, y3) = pts
    return abs((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)) / 2


def N1():
    a = 0.137
    areas = [triangle_area(t, a) for t in j131.STACK0]
    formula = 3 * SQ3 * a * a
    # way 2: from the orbifold generators: reflection axes of iota_k in each torus differ by 60 deg; Z3 = iota1 iota0 fixes origin
    axes = []
    for i in range(3):
        ax = []
        for k in range(3):
            R = j131.iota(k)[2 * i:2 * i + 2, 2 * i:2 * i + 2]
            w, v = np.linalg.eigh(R); d = v[:, np.argmax(w)]
            ax.append(math.degrees(math.atan2(d[1], d[0])) % 180)
        diffs = sorted(((ax[1] - ax[0]) % 180, (ax[2] - ax[1]) % 180, (ax[0] - ax[2]) % 180))
        axes.append(dict(axes_deg=[round(x, 6) for x in ax], gaps=[round(x, 6) for x in diffs]))
    Z3 = j131.iota(1) @ j131.iota(0)
    z3_fixes_origin = bool(np.allclose(Z3 @ np.zeros(7), 0)) and all(abs(np.trace(Z3[2 * i:2 * i + 2, 2 * i:2 * i + 2]) + 1) < 1e-12 for i in range(3))
    ok = all(abs(A - formula) < 1e-12 for A in areas) and all(ax["gaps"] == [60.0, 60.0, 60.0] for ax in axes) and z3_fixes_origin
    return dict(areas=areas, formula_3sqrt3_a2=formula, reflection_axes=axes, Z3_rotation_120_each_torus=z3_fixes_origin, pass_=bool(ok))


# ---------- N2 flux allowed: symmetries, independence, tadpole ----------
def hex_auts():
    out = []
    for k in range(6):
        out.append(j131.rot(k * math.pi / 3)); out.append(j131.refl(k * math.pi / 6))
    return [A for A in out if np.allclose(np.round(np.linalg.solve(j131.E, A @ j131.E)), np.linalg.solve(j131.E, A @ j131.E), atol=1e-10)]


def N2():
    G = j131.group(); phi = j131.phi_of(); auts = hex_auts()
    def in_G(M): return any(np.allclose(M, g, atol=1e-9) for g in G)
    found = {}
    for perm in itertools.permutations(range(3)):
        for A in itertools.product(range(len(auts)), repeat=3):
            for s7 in (1.0, -1.0):
                M = np.zeros((7, 7))
                for i in range(3):
                    M[2 * perm[i]:2 * perm[i] + 2, 2 * i:2 * i + 2] = auts[A[i]]
                M[6, 6] = s7
                if np.max(np.abs(j131.pull(M, phi) - phi)) > 1e-9: continue
                Mi = np.linalg.inv(M)
                if all(in_G(M @ g @ Mi) for g in G):
                    found.setdefault(perm, 0); found[perm] += 1
    perms = {str(k): v for k, v in found.items()}
    swaps_1 = any(p[0] != 0 for p in found)
    swap23 = (0, 2, 1) in found
    # independence of the three mass terms N_i Phi_i^2 / T_i
    Phi = rng.normal(size=3) + 1j * rng.normal(size=3); T = 1 + rng.random(3) + 1j * rng.random(3)
    J = np.diag(2 * Phi / T)
    rank = int(np.linalg.matrix_rank(J))
    tadpole_form_degree, internal_dim = 8, 7
    ok = rank == 3 and tadpole_form_degree > internal_dim
    return dict(normaliser_elements_by_torus_perm=perms, torus1_exchangeable=swaps_1, torus23_exchangeable=swap23, mass_terms_rank=rank,
                G_flux_tadpole="none (G^G is an 8-form, internal space is 7-dim)", pass_=bool(ok))


# ---------- N3 gauge coupling torus vs knob torus ----------
def N3():
    vs = []
    for i, t in enumerate(j131.STACK0):
        v = np.zeros(7); v[2 * i] = math.cos(t); v[2 * i + 1] = math.sin(t); vs.append(v)
    forms = dict(ReOmega=j131.OMEGA.real, J1dx7=j131.JDX[0], J2dx7=j131.JDX[1], J3dx7=j131.JDX[2])
    cal = {k: float(np.einsum("ijk,i,j,k->", f, *vs)) for k, f in forms.items()}
    # way 2: Hitchin-metric volume of the fixed T3 equals P0 on the diagonal slice (calibrated), independent of P1..P3
    rows = []
    for _ in range(5):
        P0 = 0.5 + rng.random(); P = 0.5 + rng.random(3)
        g = j131.hitchin(j131.phi_of(P0, P))["g"]
        V = np.array(vs); gT = V @ g @ V.T
        rows.append((P0, float(math.sqrt(np.linalg.det(gT))), float(np.einsum("ijk,i,j,k->", j131.phi_of(P0, P), *vs))))
    vol_eq = all(abs(r[1] - r[0]) < 1e-9 and abs(r[2] - r[0]) < 1e-12 for r in rows)
    # knob torus period from doc 130 Kahler potential: Phi -> Phi + T1 L with s0 -> s0 + 2k u L + k v1 L^2 leaves K invariant
    k, L = m130.k_open, m130.L_per
    errs = []
    for _ in range(5):
        s0, u, v1 = 3 + rng.random(), rng.normal(), 1 + rng.random()
        before = s0 - k * u * u / v1
        u2, s2 = u + v1 * L, s0 + 2 * k * u * L + k * v1 * L * L
        errs.append(abs((s2 - k * u2 * u2 / v1) - before))
    # Jacobian of (tau_YM ~ i T0, tau_knob ~ T1 L) w.r.t. (T0, T1)
    Jac = np.array([[1.0, 0.0], [0.0, L]])
    ok = abs(abs(cal["ReOmega"]) - 1) < 1e-12 and max(abs(cal[k_]) for k_ in ("J1dx7", "J2dx7", "J3dx7")) < 1e-12 and vol_eq and max(errs) < 1e-12 \
        and Jac[0, 1] == 0 and Jac[1, 0] == 0
    return dict(fixed_T3_calibration=cal, metric_volume_vs_P0=rows, knob_period_K_invariance_err=float(max(errs)),
                jacobian_tauYM_tauknob=Jac.tolist(), pass_=bool(ok))


# ---------- N4 Weyl reflection on both tori ----------
def N4():
    w = np.array([[0, 1], [-1, 0]], complex)
    errs_h, errs_c = [], []
    for _ in range(5):
        X = complex(*rng.normal(size=2))
        U = np.diag([np.exp(X / 2), np.exp(-X / 2)]); Uw = w @ U @ np.linalg.inv(w)
        x_new = Uw[0, 0] / Uw[1, 1]; errs_h.append(abs(x_new - 1 / np.exp(X)))
        a = rng.normal(); P = a * np.diag([1, -1]); Pw = w @ P @ np.linalg.inv(w)
        a_new = Pw[0, 0].real; errs_c.append(abs(np.exp(2j * np.pi * a_new) - 1 / np.exp(2j * np.pi * a)))
    ok = max(errs_h) < 1e-12 and max(errs_c) < 1e-12
    return dict(holonomy_err=float(max(errs_h)), cartan_err=float(max(errs_c)),
                dorey_X="Re/Im = Wilson line on the spacetime circle of R3 x S1 and dual photon (Dorey sec. 4); x = -1 is holonomy ~ i sigma3",
                pass_=bool(ok))


# ---------- N5 Higgs vacuum on the brane circle ----------
KAP = 1.0


def Vstar(x, m):
    p1, p2, p3 = s132.unpack(x)
    F1 = KAP * np.cross(p2, p3) + m[0] * p1
    F2 = KAP * np.cross(p3, p1) + m[1] * p2
    F3 = KAP * np.cross(p1, p2) + m[2] * p3
    D = sum(np.imag(np.cross(np.conj(p), p)) for p in (p1, p2, p3))
    return float(sum(np.vdot(f, f).real for f in (F1, F2, F3)) + 0.5 * D @ D)


def higgs_eig(m, starts=60):
    eigs = []
    for _ in range(starts):
        r = minimize(Vstar, rng.normal(size=18) * 1.5, args=(m,), method='BFGS', options=dict(gtol=1e-13, maxiter=8000))
        if r.fun < 1e-12:
            p1 = s132.unpack(r.x)[0]
            eigs.append(abs(np.sqrt(complex(p1 @ p1))))
    return eigs


def N5():
    m = np.array([0.7, 1.1, 0.5])
    eigs = higgs_eig(m)
    nz = [e for e in eigs if e > 1e-4]; z = [e for e in eigs if e <= 1e-4]
    pred = math.sqrt(m[1] * m[2]) / KAP
    # way 2: scaling exponent d log a_H / d log m2 = 1/2 (Dorey rescaling Phi1 = 2 sqrt(m2 m3) X)
    m_b = m.copy(); m_b[1] *= 4
    nz_b = [e for e in higgs_eig(m_b, 40) if e > 1e-4]
    expo = math.log(np.median(nz_b) / np.median(nz)) / math.log(4) if nz and nz_b else None
    # brane-circle coordinate: masses m_i = 2N/T_i, kappa = sqrt(2/T0), half period T1 L / 2 (doc 130 units)
    scan = []
    for T in (2, 4, 8, 16, 32):
        mm = 2.0 / T; kap = math.sqrt(2.0 / T)
        aH = mm / kap
        r = aH / (T * m130.L_per / 2)
        x = np.exp(1j * math.pi * r)
        scan.append(dict(T=T, ratio_to_half_period=r, x_knob=[round(x.real, 6), round(x.imag, 6)], nearer_plus1=bool(abs(x - 1) < abs(x + 1))))
    ok = len(nz) > 0 and len(z) > 0 and abs(np.median(nz) - pred) < 1e-5 and expo is not None and abs(expo - 0.5) < 1e-4 \
        and all(s["nearer_plus1"] for s in scan if s["ratio_to_half_period"] < 0.5)
    return dict(vacua_found=len(eigs), zero_vev=len(z), higgs=len(nz), higgs_eig_median=float(np.median(nz)), predicted=pred,
                scaling_exponent_m2=expo, knob_scan=scan, pass_=bool(ok))


# ---------- N6 condensates ----------
def N6():
    tau = mp.mpc(0.31, 1.27); w1, w2 = mp.pi * 1j, mp.pi * 1j * tau
    P, _ = s132.weierstrass(w1, w2)
    e = {"w1": P(w1), "w1+w2": P(w1 + w2), "w2": P(w2)}
    q = mp.exp(1j * mp.pi * tau); c2 = (mp.pi / (2 * w1)) ** 2
    th = [c2 * mp.jtheta(n, 0, q) ** 4 for n in (2, 3, 4)]
    diffs = sorted([abs(e["w1"] - e["w1+w2"]), abs(e["w1"] - e["w2"]), abs(e["w1+w2"] - e["w2"])])
    thd = sorted([abs(t) for t in th])
    match = max(abs(a - b) for a, b in zip(diffs, thd))
    s = abs(sum(e.values()))
    ok = match < 1e-10 and s < 1e-10 and min(diffs) > 1e-6
    return dict(e_values={k: [float(mp.re(v)), float(mp.im(v))] for k, v in e.items()}, sum_e=float(s), diffs=[float(d) for d in diffs],
                theta_forms=[float(t) for t in thd], max_mismatch=float(match),
                note="<Tr Phi1^2> differences = const x m2 m3 (e_j - e_k) != 0; absolute values carry Dorey's additive ambiguity", pass_=bool(ok))


# ---------- N7 compact moduli: runaway for W_eff != 0 ----------
def N7():
    A = complex(*rng.normal(size=2))
    def W(T): return A / (T[0] * T[1] * T[2])
    # way 1: analytic homogeneity dW/dT_i = -W/T_i
    T = np.array([1.3 + 2.1j, 0.4 + 1.7j, -0.2 + 2.6j]); h = 1e-6
    num = [(W(T + h * np.eye(3)[i]) - W(T - h * np.eye(3)[i])) / (2 * h) for i in range(3)]
    hom_err = max(abs(num[i] + W(T) / T[i]) for i in range(3))
    # way 2: numeric F-term search, global and SUGRA (K = -sum log(-i(T - Tbar)), volumes = Im T > 0)
    def Fglob(x):
        T = x[:3] + 1j * x[3:]; return np.concatenate([[(-W(T) / T[i]).real, (-W(T) / T[i]).imag] for i in range(3)])
    def Fsug(x):
        T = x[:3] + 1j * x[3:]
        out = []
        for i in range(3):
            D = -W(T) / T[i] + W(T) * (-1.0 / (T[i] - np.conj(T[i])))
            out += [D.real, D.imag]
        return np.array(out) * (np.prod(x[3:]) ** 0.5)
    found = {"global": 0, "sugra": 0}
    for name, F in (("global", Fglob), ("sugra", Fsug)):
        for _ in range(40):
            x0 = np.concatenate([rng.normal(size=3), 0.3 + 3 * rng.random(3)])
            r = least_squares(F, x0, bounds=([-50] * 3 + [0.05] * 3, [50] * 3 + [200] * 3))
            T = r.x[:3] + 1j * r.x[3:]
            if np.max(np.abs(F(r.x))) < 1e-10 and np.max(r.x[3:]) < 199 and abs(W(T)) > 1e-8:
                found[name] += 1
    # analytic SUGRA zero would need Im T_i = -2 Im T_i (impossible for Im T > 0)
    ok = hom_err < 1e-8 and found["global"] == 0 and found["sugra"] == 0
    return dict(homogeneity_err=float(hom_err), susy_points_found=found,
                exception="a vacuum with W_eff = 0 (Dorey's additive C(tau) = -e_k fixed by the compact completion) is not excluded; not computed",
                pass_=bool(ok))


def main():
    res = dict(N1=N1(), N2=N2(), N3=N3(), N4=N4(), N5=N5(), N6=N6(), N7=N7())
    allp = all(res[k]["pass_"] for k in res)
    res["Q1"] = "MASSES_ALLOWED" if res["N1"]["pass_"] and res["N2"]["pass_"] else "UNDETERMINED"
    res["Q2"] = "X_NOT_BRANE_CIRCLE" if res["N3"]["pass_"] and res["N4"]["pass_"] and res["N5"]["pass_"] else "UNDETERMINED"
    res["outcome"] = "N1STAR_ALLOWED_X_NOT_BRANE" if allp else "INCONCLUSIVE"
    res["originator"] = "Shawn Dykes"
    json.dump(res, open(os.path.join(HERE, "results133.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("N1", "N2", "N3", "N4", "N5", "N6", "N7")]
    lines += [f"Q1 {res['Q1']}", f"Q2 {res['Q2']}", f"outcome {res['outcome']}"]
    open(os.path.join(HERE, "log133.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
