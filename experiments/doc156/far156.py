"""Doc 156: remaining sectors of the two-weight test on R^3 x Taub-NUT, and term-by-term Lemma 4.75 boundary terms.
Originator: Shawn Dykes.  Criteria: criteria156.json + amendment156.json (committed before this file).
Writes results156.json, log156.txt.   Usage: python far156.py [S1|S2|S3|S3fast|all]"""
import json, math, os, sys, time
import numpy as np
from engine156 import *

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)


def slope(x, y):
    return float(np.polyfit(np.log(np.asarray(x, float)), np.log(np.abs(np.asarray(y, float))), 1)[0])


def rand_points(n, seed=7, dim=7):
    rng = np.random.default_rng(seed)
    pts = []
    for _ in range(n):
        x = rng.uniform(0.4, 2.0, 3) * np.array([rng.choice([-1, 1]), rng.choice([-1, 1]), 1.0])
        t = rng.uniform(-1, 1, 3)
        tau = rng.uniform(0, 1)
        pts.append(np.concatenate([t, x, [tau]]) if dim == 7 else np.concatenate([x, [tau]]))
    return pts


def relmax(a, b, floor=1e-12):
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), floor))


# ============================ S1: structure ============================
def S1():
    import sympy as sy
    out = {}
    x1, x2, x3 = sy.symbols("x1 x2 x3", real=True)
    X = [x1, x2, x3]
    r = sy.sqrt(x1**2 + x2**2 + x3**2)
    q = sy.Rational(1, 2)
    V = 1 + q / r
    A = [q * x2 / (r * (r + x3)), -q * x1 / (r * (r + x3)), 0]
    # (way 1) exact symbolic: curl A = grad V
    curl = [sy.diff(A[2], x2) - sy.diff(A[1], x3), sy.diff(A[0], x3) - sy.diff(A[2], x1), sy.diff(A[1], x1) - sy.diff(A[0], x2)]
    gradV = [sy.diff(V, v) for v in X]
    pts4 = rand_points(6, dim=4)
    sub = lambda e, p: float(e.subs({x1: p[0], x2: p[1], x3: p[2]}))
    curl_err = max(abs(sub(curl[i] - gradV[i], p)) for i in range(3) for p in pts4)
    # symbolic metric and forms in (x1,x2,x3,tau)
    lam = [A[0] / V, A[1] / V, A[2] / V, 1 / V]
    co = X + [None]
    def dco(e, i):
        return sy.diff(e, X[i]) if i < 3 else 0
    Fsym = [[dco(lam[j], i) - dco(lam[i], j) for j in range(4)] for i in range(4)]
    # dF = 0 symbolic (cyclic sums)
    dF_err = 0.0
    for p in pts4:
        for (i, j, k) in itertools.combinations(range(4), 3):
            e = dco(Fsym[j][k], i) + dco(Fsym[k][i], j) + dco(Fsym[i][j], k)
            dF_err = max(dF_err, abs(sub(e, p)))
    Ffun = [[sy.lambdify(X, Fsym[i][j]) for j in range(4)] for i in range(4)]
    def F_exact(p):
        M = np.array([[Ffun[i][j](*p[:3]) for j in range(4)] for i in range(4)], float)
        _, _, c = combos(4, 2)
        return np.array([M[i, j] for (i, j) in c])
    # symbolic metric, Christoffel from exact derivatives
    gs = sy.zeros(4, 4)
    for i in range(3):
        for j in range(3):
            gs[i, j] = (V if i == j else 0) + A[i] * A[j] / V
        gs[i, 3] = gs[3, i] = A[i] / V
    gs[3, 3] = 1 / V
    dgs = [[[sy.lambdify(X, sy.diff(gs[a, b], X[c])) if c < 3 else None for c in range(4)] for b in range(4)] for a in range(4)]
    def dg_num(p):
        D = np.zeros((4, 4, 4))
        for a in range(4):
            for b in range(4):
                for c in range(3):
                    D[a, b, c] = dgs[a][b][c](*p[:3])
        return D
    def christoffel(p):
        g = g_tn(p); gi = np.linalg.inv(g); D = dg_num(p)
        G = np.zeros((4, 4, 4))
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    G[a, b, c] = 0.5 * sum(gi[a, e] * (D[e, c, b] + D[e, b, c] - D[b, c, e]) for e in range(4))
        return G
    # omega symbolic
    def omega_sym(a):
        M = [[0] * 4 for _ in range(4)]
        # dtau^dx_a + A_i dx_i^dx_a - V sum_{b<c} eps dx_b^dx_c
        def add(i, j, v):
            M[i][j] += v; M[j][i] -= v
        add(3, a, 1)
        for i in range(3):
            add(i, a, A[i])
        for b in range(3):
            for c in range(b + 1, 3):
                if EPS3[a, b, c] != 0:
                    add(b, c, -int(EPS3[a, b, c]) * V)
        return M
    def cov_deriv_max(M, p):
        G = christoffel(p)
        Mn = np.array([[sy.lambdify(X, M[i][j])(*p[:3]) if M[i][j] != 0 else 0.0 for j in range(4)] for i in range(4)], float)
        dM = np.zeros((4, 4, 4))
        for i in range(4):
            for j in range(4):
                for m in range(3):
                    dM[m, i, j] = float(sy.diff(M[i][j], X[m]).subs({x1: p[0], x2: p[1], x3: p[2]})) if M[i][j] != 0 else 0.0
        best = 0.0
        for m in range(4):
            for i in range(4):
                for j in range(4):
                    v = dM[m, i, j] - sum(G[s, m, i] * Mn[s, j] + G[s, m, j] * Mn[i, s] for s in range(4))
                    best = max(best, abs(v))
        return best
    pts_c = pts4[:3]
    par_omega = max(cov_deriv_max(omega_sym(a), p) for a in range(3) for p in pts_c)
    par_F = max(cov_deriv_max(Fsym, p) for p in pts_c)
    # ASD / SD, exact components, numeric star
    lamfn = form_from_terms(4, 1, lam_terms(0))
    Fn = ENG4.d(lamfn, 1)
    sd_F = max(np.max(np.abs(ENG4.star(F_exact, 2)(p) + F_exact(p))) for p in pts4)
    sd_om = []
    for a in range(3):
        om = form_from_terms(4, 2, omega_terms(a, 0))
        sd_om.append(max(np.max(np.abs(ENG4.star(om, 2)(p) - om(p))) for p in pts4))
    # closed form |F|^2 = 2 q^2 V^-4 r^-4, symbolic integral
    rr = sy.symbols("rr", positive=True)
    Vr = 1 + q / rr
    nF_sym = sy.simplify(4 * sy.pi * (4 * sy.pi * q) * sy.integrate(2 * q**2 * Vr**-4 * rr**-4 * Vr * rr**2, (rr, 0, sy.oo)))
    nF_closed = float(nF_sym)
    out["way1_symbolic"] = dict(curlA_minus_gradV_max=curl_err, dF_cyclic_max=dF_err, ASD_F_max_dev=sd_F, SD_omega_max_dev=max(sd_om),
                                nabla_omega_max=par_omega, nabla_F_max_control=par_F, norm2_F_closed=nF_closed, norm2_F_target=float(4 * math.pi * ELL * Q))
    log(f"S1 way1 (sympy): curl A - grad V {curl_err:.1e}; dF {dF_err:.1e}; *F+F {sd_F:.1e}; *omega-omega {max(sd_om):.1e}; "
        f"|nabla omega| {par_omega:.1e}; |nabla F| (control, must be nonzero) {par_F:.3f}; ||F||^2 {nF_closed:.6f} (4 pi ell q = {4*math.pi*ELL*Q:.6f})")

    # ---- way 2: numeric engine
    pts = pts4[:4]
    w2 = {}
    w2["dF"] = max(np.max(np.abs(ENG4.d(Fn, 2)(p))) for p in pts)
    w2["F_vs_exact"] = max(relmax(Fn(p), F_exact(p)) for p in pts)
    w2["star_F_over_F_sign"] = float(np.median(ENG4.star(Fn, 2)(pts[0]) / Fn(pts[0])))
    w2["lap_F_rel"] = max(np.max(np.abs(ENG4.lap(Fn, 2)(p))) / np.max(np.abs(Fn(p))) for p in pts)
    om_fns = [form_from_terms(4, 2, omega_terms(a, 0)) for a in range(3)]
    w2["lap_omega_max"] = max(np.max(np.abs(ENG4.lap(o, 2)(p))) for o in om_fns for p in pts)
    rF = lambda p: (1 + np.linalg.norm(p[:3])) * Fn(p)
    w2["lap_(1+r)F_rel_control"] = max(np.max(np.abs(ENG4.lap(rF, 2)(p))) / np.max(np.abs(Fn(p))) for p in pts)
    # norm by quadrature of the engine's pointwise norm along a generic direction
    nd = np.array([0.3, 0.4, math.sqrt(1 - 0.25)])
    xg, wg = np.polynomial.legendre.leggauss(400)
    u = 0.5 * (xg + 1); wu = 0.5 * wg
    rr_ = u / (1 - u); drr = 1 / (1 - u) ** 2
    n2 = ENG4.norm2(Fn, 2)
    integ = np.array([n2(np.concatenate([r_ * nd, [0.0]])) * (1 + Q / r_) * r_**2 for r_ in rr_])
    nF_num = 4 * math.pi * ELL * float(np.sum(integ * drr * wu))
    w2["norm2_F_quadrature"] = nF_num
    out["way2_numeric_4D"] = w2
    log(f"S1 way2 (engine, 4D): dF {w2['dF']:.1e}; F vs exact {w2['F_vs_exact']:.1e}; *F = {w2['star_F_over_F_sign']:+.0f} F; "
        f"lap F rel {w2['lap_F_rel']:.1e}; lap omega {w2['lap_omega_max']:.1e}; lap (1+r)F rel (control) {w2['lap_(1+r)F_rel_control']:.2f}; ||F||^2 quad {nF_num:.6f}")

    # ---- 7D scalar reductions
    pts7 = rand_points(3, seed=11, dim=7)
    fs = lambda p: math.sin(p[0] + 0.7 * p[1]) * math.exp(p[3]) * math.cos(p[4] + 0.5 * p[5])
    f_arr = lambda p: np.array([fs(p)])
    def grad_f(p):
        s1 = math.cos(p[0] + 0.7 * p[1]) * math.exp(p[3]) * math.cos(p[4] + 0.5 * p[5])
        g = np.zeros(7)
        g[0] = s1; g[1] = 0.7 * s1
        g[3] = fs(p); g[4] = -math.sin(p[0] + 0.7 * p[1]) * math.exp(p[3]) * math.sin(p[4] + 0.5 * p[5])
        g[5] = 0.5 * g[4]
        return g
    def lap_f_analytic(p):
        V = Vf(p[3:6])
        return (1.49 + 0.25 / V) * fs(p)
    s7 = {}
    s7["lap7_f_engine_vs_analytic"] = max(abs(ENG7.lap(f_arr, 0)(p)[0] - lap_f_analytic(p)) / abs(lap_f_analytic(p)) for p in pts7)
    # f * omega_a
    err_sc, err_sc_ctl = 0.0, 0.0
    for a in range(3):
        om7 = form_from_terms(7, 2, omega_terms(a, 3))
        fom = lambda p, om7=om7: fs(p) * om7(p)
        fom_c = lambda p, om7=om7: (1 + np.linalg.norm(p[3:6])) * fs(p) * om7(p)
        for p in pts7:
            lhs = ENG7.lap(fom, 2)(p); rhs = lap_f_analytic(p) * om7(p)
            err_sc = max(err_sc, relmax(lhs, rhs))
            lhs_c = ENG7.lap(fom_c, 2)(p); rhs_c = ((1 + np.linalg.norm(p[3:6])) * lap_f_analytic(p)) * om7(p)
            err_sc_ctl = max(err_sc_ctl, relmax(lhs_c, rhs_c))
    s7["lap7(f omega_a) - (lap f) omega_a rel"] = err_sc
    s7["control (1+r) f omega_a rel (must be large)"] = err_sc_ctl
    # I_a d f : (I_a alpha)_j = v^i omega_ij , v = g^-1 alpha
    def Iform(a, fac=None):
        om7 = form_from_terms(7, 2, omega_terms(a, 3))
        def fn(p, gradfun):
            g = g_7(p); v = np.linalg.inv(g) @ gradfun(p)
            M = np.zeros((7, 7)); _, _, c = combos(7, 2); o = om7(p)
            for (i, j), val in zip(c, o):
                M[i, j] = val; M[j, i] = -val
            res = v @ M
            return res * (fac(p) if fac else 1.0)
        return fn
    err_I, err_I_ctl = 0.0, 0.0
    for a in range(3):
        Ia = Iform(a)
        alpha = lambda p, Ia=Ia: Ia(p, grad_f)
        # d(Delta f): analytic gradient of (1.49 + .25/V) f
        def grad_lapf(p):
            V = Vf(p[3:6]); rn = np.linalg.norm(p[3:6])
            gr = (1.49 + 0.25 / V) * grad_f(p)
            gr[3:6] += 0.25 * fs(p) * (Q / rn**3) * p[3:6] / V**2 * (1.0)   # d(1/V)/dx = (q/r^3 x)/V^2
            return gr
        rhs_fn = lambda p, Ia=Ia: Ia(p, grad_lapf)
        fac_c = lambda p: 1 + np.linalg.norm(p[3:6])
        alpha_c = lambda p, Ia=Ia: fac_c(p) * Ia(p, grad_f)
        for p in pts7:
            lhs = ENG7.lap(alpha, 1)(p)
            err_I = max(err_I, relmax(lhs, rhs_fn(p)))
            lhs_c = ENG7.lap(alpha_c, 1)(p)
            err_I_ctl = max(err_I_ctl, relmax(lhs_c, fac_c(p) * rhs_fn(p)))
    s7["lap7(I_a d f) - I_a d(lap f) rel"] = err_I
    s7["control (1+r) I_a d f rel (must be large)"] = err_I_ctl
    out["way2_numeric_7D_scalar_reduction"] = s7
    log("S1 7D: " + "; ".join(f"{k} {v:.2e}" for k, v in s7.items()))
    ok = (curl_err < 1e-10 and dF_err < 1e-10 and sd_F < 1e-10 and max(sd_om) < 1e-10 and par_omega < 1e-9 and par_F > 1e-2
          and abs(nF_closed - 4 * math.pi * ELL * Q) < 1e-9
          and w2["dF"] < 1e-7 and w2["F_vs_exact"] < 1e-5 and abs(w2["star_F_over_F_sign"] + 1) < 1e-6 and w2["lap_F_rel"] < 1e-5
          and w2["lap_omega_max"] < 1e-5 and w2["lap_(1+r)F_rel_control"] > 1e-2
          and abs(nF_num / nF_closed - 1) < 1e-4
          and s7["lap7_f_engine_vs_analytic"] < 1e-6 and err_sc < 1e-5 and err_sc_ctl > 1e-2 and err_I < 1e-5 and err_I_ctl > 1e-2)
    out["S1_pass"] = bool(ok)
    log("S1 pass", ok)
    return out


# ============================ S2: slow sector ============================
def S2():
    out = {}
    pts7 = rand_points(3, seed=13, dim=7)
    lam = form_from_terms(4, 1, lam_terms(0))
    Fn4 = ENG4.d(lam, 1)
    _, _, c2 = combos(4, 2)
    def F7(p):   # F as a 7-form-index 2-form (TN indices 3..6)
        a4 = Fn4(p[3:])
        return form_from_terms(7, 2, [(float(v), (3 + i, 3 + j)) for (i, j), v in zip(c2, a4)])(p) if False else _F7(p)
    def _F7(p):
        a4 = Fn4(p[3:]); arr = np.zeros(len(combos(7, 2)[0])); idx = combos(7, 2)[1]
        for (i, j), v in zip(c2, a4):
            arr[idx[(3 + i, 3 + j)]] = v
        return arr
    def F7_3(p):  # dt_1 ^ F, 3-form
        a4 = Fn4(p[3:]); arr = np.zeros(len(combos(7, 3)[0])); idx = combos(7, 3)[1]
        for (i, j), v in zip(c2, a4):
            arr[idx[(0, 3 + i, 3 + j)]] = v
        return arr
    cg = lambda p: math.exp(-float(p[0] ** 2 + p[1] ** 2 + p[2] ** 2))
    lap_c = lambda p: -(4 * float(p[0] ** 2 + p[1] ** 2 + p[2] ** 2) - 6) * cg(p) * (-1.0)  # Delta = -nabla^2 ; nabla^2 e^{-s^2} = (4 s^2 - 6) e^{-s^2}
    # Delta_t c = -(4s^2-6) c
    lap_c = lambda p: -(4 * float(p[0] ** 2 + p[1] ** 2 + p[2] ** 2) - 6) * cg(p)
    e2, e3, ectl = 0.0, 0.0, 0.0
    for p in pts7:
        lhs2 = ENG7.lap(lambda p_: cg(p_) * _F7(p_), 2)(p); rhs2 = lap_c(p) * _F7(p)
        e2 = max(e2, relmax(lhs2, rhs2))
        lhs3 = ENG7.lap(lambda p_: cg(p_) * F7_3(p_), 3)(p); rhs3 = lap_c(p) * F7_3(p)
        e3 = max(e3, relmax(lhs3, rhs3))
        fr = lambda p_: (1 + np.linalg.norm(p_[3:6])) * cg(p_) * _F7(p_)
        lhs_c = ENG7.lap(fr, 2)(p); rhs_c = (1 + np.linalg.norm(p[3:6])) * lap_c(p) * _F7(p)
        ectl = max(ectl, relmax(lhs_c, rhs_c))
    # harmonic coefficient 1/|t| (away from t = 0)
    ph = [np.concatenate([np.array([1.0, 0.6, 0.8]) * s, p[3:]]) for s, p in zip([1.5, 2.0, 3.0], pts7)]
    ch = lambda p: 1.0 / np.linalg.norm(p[:3])
    eh = max(np.max(np.abs(ENG7.lap(lambda p_: ch(p_) * _F7(p_), 2)(p))) / np.max(np.abs(_F7(p)) * ch(p)) for p in ph)
    out["way2_engine_7D"] = {"lap7(c F2) - (lap_t c) F rel": e2, "lap7(c dt1^F) - (lap_t c) dt1^F rel": e3,
                             "harmonic c=1/|t| residual rel": eh, "control (1+r)cF rel (must be large)": ectl}
    log("S2 way2 (7D engine): " + "; ".join(f"{k} {v:.2e}" for k, v in out["way2_engine_7D"].items()))
    # ---- Poisson in R^3: positive Laplacian, source Gaussian sigma=1 ; c(D) = (1/4pi)[ (1/D) int_{<D} s + int_{>D} s/|t| ]
    Qs = math.pi ** 1.5
    Ds = np.array([5.0, 10.0, 20.0, 40.0, 80.0, 160.0])
    def c_numeric(D, n=200001):
        t1 = np.linspace(0, D, n); t2 = np.linspace(D, D + 12, n)
        a = np.trapezoid(np.exp(-t1**2) * 4 * math.pi * t1**2, t1) / D
        b = np.trapezoid(np.exp(-t2**2) * 4 * math.pi * t2, t2)
        return (a + b) / (4 * math.pi)
    cn = np.array([c_numeric(D) for D in Ds])
    ratio = cn * Ds / (Qs / (4 * math.pi))
    # check Delta_t c = source numerically (second difference) at D=5, 10
    resid = []
    for D in (5.0, 10.0):
        h = 0.01
        lap = -((c_numeric(D + h) - 2 * c_numeric(D) + c_numeric(D - h)) / h**2 + 2 / D * (c_numeric(D + h) - c_numeric(D - h)) / (2 * h))
        resid.append(lap / math.exp(-D**2) if D < 4 else lap)
    out["poisson"] = dict(D=Ds.tolist(), c_times_D_over_Q4pi=ratio.tolist(), rel_err_D20=float(abs(ratio[2] - 1)))
    log("S2 Poisson (shell theorem): c(D) D / (Q/4pi) at D = 5..160: " + ", ".join(f"{x:.6f}" for x in ratio))
    # ---- rates of |c F|: face (fixed r) and generic ray; TN F norm via engine
    n2 = ENG4.norm2(Fn4, 2)
    nd = np.array([0.3, 0.4, math.sqrt(1 - 0.25)])
    Fnorm = lambda r_: math.sqrt(n2(np.concatenate([r_ * nd, [0.0]])))
    Dl = np.array([20.0, 40.0, 80.0, 160.0, 320.0])
    cD = (Qs / (4 * math.pi)) / Dl
    face = cD * np.array([Fnorm(1.0)] * len(Dl))
    gen = cD * np.array([Fnorm(D) for D in Dl])
    mu, nu = slope(Dl, face), slope(Dl, gen)
    # control: scalar sector of doc 151: mu = nu = -4 (amplitude from its Gauss law); here only the exponents are compared
    out["rates"] = dict(mu_face=mu, nu_generic=nu, corner_rule_nu_minus_mu_minus_2=nu - (mu - 2))
    log(f"S2 rates of |c F| for the F-sector tail c = Q/(4 pi D): face mu {mu:.4f} (pred -1), generic ray nu {nu:.4f} (pred -3), nu-(mu-2) = {nu-(mu-2):.4f}; doc 151 scalar-sector control: mu = nu = -4")
    ok = (e2 < 1e-5 and e3 < 1e-5 and eh < 1e-5 and ectl > 1e-2 and abs(ratio[2] - 1) < 1e-3 and abs(ratio[-1] - 1) < 1e-3
          and abs(mu + 1) < 0.02 and abs(nu + 3) < 0.05)
    out["S2_pass"] = bool(ok)
    log("S2 pass", ok)
    return out


# ============================ S3: term-by-term boundary terms ============================
QCH = 1.0   # tail charge Q of the candidates (all boundary terms scale like Q^2)
R_TUBE = 2.0


def c_slow(s):
    return QCH / (4 * math.pi) * (s * s + 1.0) ** -0.5


def c_fast(s):
    return QCH / (4 * math.pi) * (s * s + 1.0) ** -1.0


def build_forms(cfun):
    cs = lambda p: cfun(float(np.linalg.norm(p[:3])))
    X = form_from_terms(7, 1, lam_terms(3, fac=cs))
    lam7 = form_from_terms(7, 1, lam_terms(3))
    dX = ENG7.d(X, 1)
    F7 = ENG7.d(lam7, 1)
    dXb = lambda p: cs(p) * F7(p)                      # c F part
    dXa = lambda p: dX(p) - dXb(p)                     # dc ^ V^-1 eta part
    phi0 = form_from_terms(7, 3, [(1.0, (0, 1, 2))])
    ph1_terms = []
    for a in range(3):
        for (cf, ind) in omega_terms(a, 3):
            ph1_terms.append((cf, (a,) + ind))
    phi1 = form_from_terms(7, 3, ph1_terms)
    Theta = form_from_terms(7, 4, [(((lambda p, cf=cf: -cs(p) * cf(p)) if callable(cf) else (lambda p, cf=cf: -cs(p) * cf)), (0, 1, 2) + ind)
                                   for (cf, ind) in lam_terms(3)])
    zeta = ENG7.d(Theta, 4)
    return dict(X=X, dX=dX, dXa=dXa, dXb=dXb, phi0=phi0, phi1=phi1, Theta=Theta, zeta=zeta)


def top_scalar(arr7, p):
    """7-form array (1 component) -> the scalar (*alpha) = alpha_0..6 / sqrt(g)"""
    return float(arr7[0] / math.sqrt(np.linalg.det(g_7(p))))


def point(s, r, tau=0.2):
    nd = np.array([0.3, 0.4, math.sqrt(1 - 0.25)])
    return np.concatenate([[0.0, 0.0, s], r * nd, [tau]])


def beta_B1(Fm, chan):
    phi = Fm["phi0"] if chan == 0 else Fm["phi1"]
    def f(p):
        X = Fm["X"](p); dX = Fm["dX"](p)
        return wedge(wedge(X, 1, dX, 2, 7), 3, phi(p), 3, 7)
    return f


def beta_B2(Fm):
    def f(p):
        return wedge(Fm["Theta"](p), 4, Fm["dX"](p), 2, 7)
    return f


def flux_density(beta, p, R):
    """(*beta)(grad rho) at p; rho^2 = |t|^2 + |x|^2"""
    g = g_7(p); gi = np.linalg.inv(g)
    rho = math.sqrt(float(p[:3] @ p[:3] + p[3:6] @ p[3:6]))
    drho = np.zeros(7); drho[:6] = p[:6] / rho
    comp, sg = star_table(7, 6)
    sq = math.sqrt(np.linalg.det(g))
    b = beta(p)
    raised = compound(gi, 6) @ b
    star1 = sq * sg * raised[comp]
    return float(star1 @ (gi @ drho))


def boundary_integral(beta, R, nodes_tube=24, nodes_rest=80):
    """oint_{S_R} beta, split tube (r < R_TUBE) / rest.  sigma (orientation) is applied by the caller."""
    phit = math.asin(min(1.0, R_TUBE / R))
    out = []
    for (a, b, n) in ((0.0, phit, nodes_tube), (phit, math.pi / 2, nodes_rest)):
        x, w = np.polynomial.legendre.leggauss(n)
        ph = 0.5 * (b - a) * (x + 1) + a; wph = 0.5 * (b - a) * w
        tot = 0.0
        for phv, wv in zip(ph, wph):
            s, r = R * math.cos(phv), R * math.sin(phv)
            if s < 1e-9 or r < 1e-9:
                continue
            p = point(s, r)
            V = Vf(p[3:6])
            tot += wv * R * V * s**2 * r**2 * flux_density(beta, p, R)
        out.append((4 * math.pi) ** 2 * ELL * tot)
    return out


def volume_integral(wfun, Rlist, nr=14, ns=14):
    """int_{rho < R} w V s^2 r^2 ds dr (4pi)^2 ell for each R, in (r, s) coordinates with geometric r-segments
    (refined after a first run: polar quadrature under-resolved the thin brane tube / F profile, see doc 'post-hoc adjustments')."""
    xr, wr = np.polynomial.legendre.leggauss(nr)
    xs, ws = np.polynomial.legendre.leggauss(ns)
    out = []
    for R in Rlist:
        redges = [0.0, 1.0, 2.0]
        while redges[-1] < R:
            redges.append(min(R, redges[-1] * 2.0))
        tot = 0.0
        for ra, rb in zip(redges[:-1], redges[1:]):
            rs = 0.5 * (rb - ra) * (xr + 1) + ra; wrr = 0.5 * (rb - ra) * wr
            for r, wrv in zip(rs, wrr):
                smax = math.sqrt(max(R * R - r * r, 0.0))
                sedges = [0.0, 1.0, 4.0]
                while sedges[-1] < smax:
                    sedges.append(min(smax, sedges[-1] * 2.0))
                sedges = [e for e in sedges if e <= smax] if smax > 4.0 else [0.0, smax]
                if sedges[-1] < smax:
                    sedges.append(smax)
                for sa, sb in zip(sedges[:-1], sedges[1:]):
                    ss = 0.5 * (sb - sa) * (xs + 1) + sa; wss = 0.5 * (sb - sa) * ws
                    for s_, wsv in zip(ss, wss):
                        p = point(s_, r)
                        tot += wrv * wsv * Vf(p[3:6]) * s_**2 * r**2 * wfun(p)
        out.append((4 * math.pi) ** 2 * ELL * tot)
    return np.array(out)


def calibrate_sigma(R=12.0):
    """gamma0 = i_E vol with E = t_i d/dt_i has d gamma0 = 3 vol -> flux = 3 Vol(B_R); fixes the orientation sign."""
    idx6 = combos(7, 6)[0]
    def g0(p):
        sq = math.sqrt(np.linalg.det(g_7(p)))
        out = np.zeros(len(idx6))
        for n_, J in enumerate(idx6):
            m = [i for i in range(7) if i not in J][0]
            E = p[m] if m < 3 else 0.0
            out[n_] = E * perm_sign((m,) + J) * sq
        return out
    flux = sum(boundary_integral(g0, R))
    ph_x, ph_w = np.polynomial.legendre.leggauss(60)
    vol = volume_integral(lambda p: 1.0, [R])[0]
    return 3 * vol / flux, flux, 3 * vol


def S3():
    out = {}
    sig, flux, tv = calibrate_sigma()
    out["calibration"] = dict(sigma=sig, flux=flux, three_vol=tv)
    log(f"S3 calibration: flux of t_i d_ti through S_12 = {flux:.6f}, 3 Vol(B_12) = {tv:.6f}, sigma = {sig:.6f}")
    Rl = [10.0, 20.0, 40.0, 80.0, 160.0, 320.0]
    res = {}
    for name, cf in (("slow_c=Q/(4pi)(s^2+1)^-1/2", c_slow), ("fast_control_c=Q/(4pi)(s^2+1)^-1", c_fast)):
        Fm = build_forms(cf)
        t0 = time.time()
        # way 2 volume integrals
        wB1 = lambda p: top_scalar(wedge(wedge(Fm["dX"](p), 2, Fm["dX"](p), 2, 7), 4, Fm["phi0"](p) + Fm["phi1"](p), 3, 7), p)
        wB2 = lambda p: top_scalar(wedge(Fm["zeta"](p), 5, Fm["dX"](p), 2, 7), p)
        volB1 = volume_integral(wB1, Rl)
        volB2 = volume_integral(wB2, Rl)
        # way 1 boundary integrals, split
        rows = []
        for R, v1, v2 in zip(Rl, volB1, volB2):
            b1 = [sig * x for x in boundary_integral(lambda p: beta_B1(Fm, 0)(p) + beta_B1(Fm, 1)(p), R)]
            b2 = [sig * x for x in boundary_integral(beta_B2(Fm), R)]
            rows.append(dict(R=R, B1_tube=b1[0], B1_rest=b1[1], B1_total=sum(b1), B1_volume=float(v1),
                             B2_tube=b2[0], B2_rest=b2[1], B2_total=sum(b2), B2_volume=float(v2)))
        res[name] = rows
        log(f"S3[{name}] ({time.time()-t0:.0f}s)")
        for rw in rows:
            log(f"   R={rw['R']:6.0f}  B1 tube {rw['B1_tube']:+.4e} rest {rw['B1_rest']:+.4e} total {rw['B1_total']:+.5e} vol {rw['B1_volume']:+.5e} | "
                f"B2 tube {rw['B2_tube']:+.4e} rest {rw['B2_rest']:+.4e} total {rw['B2_total']:+.5e} vol {rw['B2_volume']:+.5e}")
        Rs = [x["R"] for x in rows]
        res[name + "_slopes"] = {k: slope(Rs[1:], [x[k] for x in rows][1:]) for k in ("B1_tube", "B1_rest", "B1_total", "B1_volume", "B2_tube", "B2_rest")}
        res[name + "_stokes_max_rel"] = max(max(abs(x["B1_total"] - x["B1_volume"]) / abs(x["B1_volume"]), abs(x["B2_total"] - x["B2_volume"]) / abs(x["B2_volume"])) for x in rows)
        log(f"   log-log slopes (R >= 20): " + ", ".join(f"{k} {v:.3f}" for k, v in res[name + '_slopes'].items()) + f"; Stokes boundary-vs-volume max rel diff {res[name + '_stokes_max_rel']:.2e}")
    # analytic prediction for the slow candidate rest part and totals: B1(R) = ||F||^2 int_{rho<R} c^2 d^3t-ish ; compare R-scaling to Q^2 ell q R
    sl = res["slow_c=Q/(4pi)(s^2+1)^-1/2"]
    res["slow_total_over_Q2_ell_q_R"] = [x["B1_total"] / (QCH**2 * ELL * Q * x["R"]) for x in sl]
    log("   slow: B1_total / (Q^2 ell q R) = " + ", ".join(f"{v:.4f}" for v in res["slow_total_over_Q2_ell_q_R"]) + "  (prediction -> 1/(4pi)*... see doc)")
    # channel table at R = 20 (way 2 volume, term by term)
    Fm = build_forms(c_slow)
    def mk(i, j, chan):
        def w(p):
            di = Fm["dXa"](p) if i == "a" else Fm["dXb"](p); dj = Fm["dXa"](p) if j == "a" else Fm["dXb"](p)
            phi = Fm["phi0"](p) if chan == 0 else Fm["phi1"](p)
            return top_scalar(wedge(wedge(di, 2, dj, 2, 7), 4, phi, 3, 7), p)
        return w
    table = {}
    for (i, j) in (("a", "a"), ("a", "b"), ("b", "b")):
        for chan in (0, 1):
            table[f"dX_{i}^dX_{j}^phi_channel{chan}"] = float(volume_integral(mk(i, j, chan), [20.0])[0])
    res["channel_table_R20"] = table
    log("S3 term table (Stokes volume integrals over rho<20; a = dc^V^-1 eta part, b = c F part; channel0 = dt123, channel1 = sum dt_a^omega_a): "
        + "; ".join(f"{k}: {v:+.4e}" for k, v in table.items()))
    out["candidates"] = res
    # pass rules (amendment156): slow tube slope ~ -1, rest slope ~ +1 (B1 and B2); fast tube slope ~ -3, rest slope ~ 0; channel1 zero; Stokes agrees
    s_, f_ = res["slow_c=Q/(4pi)(s^2+1)^-1/2_slopes"], res["fast_control_c=Q/(4pi)(s^2+1)^-1_slopes"]
    chan1 = max(abs(v) for k, v in table.items() if k.endswith("channel1"))
    chan0 = max(abs(v) for k, v in table.items() if k.endswith("channel0"))
    ok = (abs(s_["B1_tube"] + 1) < 0.1 and abs(s_["B2_tube"] + 1) < 0.1 and abs(s_["B1_rest"] - 1) < 0.1 and abs(s_["B2_rest"] - 1) < 0.1
          and abs(f_["B1_tube"] + 3) < 0.2 and abs(f_["B1_rest"]) < 0.1
          and chan1 < 1e-8 * chan0 and res["slow_c=Q/(4pi)(s^2+1)^-1/2_stokes_max_rel"] < 1e-3
          and res["fast_control_c=Q/(4pi)(s^2+1)^-1_stokes_max_rel"] < 1e-3)
    out["S3_scalar_pass_rules"] = bool(ok)
    log("S3 (F-sector candidates) pass", ok)
    return out


# ============================ S3fast: scalar-sector candidate X = I_a d f ============================
def S3fast():
    import importlib.util
    from scipy.interpolate import RegularGridInterpolator
    spec = importlib.util.spec_from_file_location("tw151", os.path.join(HERE, "..", "doc151", "twoweight151.py"))
    tw = importlib.util.module_from_spec(spec); spec.loader.exec_module(tw)
    t0 = time.time()
    sol = tw.solve_face(lambda r: 1 + Q / np.maximum(r, 1e-300))
    s, r, f = sol["s"], sol["r"], sol["f"]
    fs = np.gradient(f, s, axis=0); fr = np.gradient(f, r, axis=1)
    fss = np.gradient(fs, s, axis=0); frr = np.gradient(fr, r, axis=1); fsr = np.gradient(fs, r, axis=1)
    its = {k: RegularGridInterpolator((s, r), v) for k, v in dict(f=f, fs=fs, fr=fr, fss=fss, frr=frr, fsr=fsr).items()}
    Ds = np.array([20.0, 40.0, 80.0, 160.0, 320.0])
    out = dict(runtime_s=round(time.time() - t0, 1))
    for label, pts in (("tube_r=1", np.stack([Ds, np.ones_like(Ds)], -1)), ("bulk_diagonal", np.stack([Ds / math.sqrt(2), Ds / math.sqrt(2)], -1)),
                       ("bulk_transverse_s=0", np.stack([np.zeros_like(Ds) + 1e-3, Ds], -1))):
        out[label] = {k: slope(Ds, np.maximum(np.abs(it(pts)), 1e-300)) for k, it in its.items()}
    tube = out["tube_r=1"]; bulk = out["bulk_diagonal"]
    # boundary-flux bound exponent: |X| |dX| area, X ~ I_a d f (first derivatives), dX ~ second derivatives
    e1t = max(tube["fs"], tube["fr"]); e2t = max(tube["fss"], tube["frr"], tube["fsr"])
    e1b = max(bulk["fs"], bulk["fr"]); e2b = max(bulk["fss"], bulk["frr"], bulk["fsr"])
    out["bound_exponent_tube"] = e1t + e2t + 2
    out["bound_exponent_bulk"] = e1b + e2b + 5
    log(f"S3fast scalar-sector X = I_a d f from the doc 151 solution ({out['runtime_s']} s): tube (r=1) slopes " +
        ", ".join(f"{k} {v:.2f}" for k, v in tube.items()) + "; bulk diagonal " + ", ".join(f"{k} {v:.2f}" for k, v in bulk.items()))
    log(f"S3fast bound exponents |X||dX| x area: tube {out['bound_exponent_tube']:.2f} (pred <= -6), bulk {out['bound_exponent_bulk']:.2f} (pred <= -4)")
    out["pass"] = bool(out["bound_exponent_tube"] <= -6 and out["bound_exponent_bulk"] <= -4)
    log("S3fast pass", out["pass"])
    return out


def run():
    t0 = time.time()
    out = dict(doc=156, originator="Shawn Dykes")
    out["S1"] = S1(); out["S2"] = S2(); out["S3"] = S3(); out["S3fast"] = S3fast()
    fc = out["S3"]["candidates"]["fast_control_c=Q/(4pi)(s^2+1)^-1"][-1]["B1_total"]
    asym = (4 * math.pi * ELL * Q) * QCH**2 / (16 * math.pi**2) * (4 * math.pi * math.pi / 4) / (4 * math.pi)  # ||F||^2 int c^2 d^3t
    # ||F||^2 * int c^2 d^3t = 4 pi^2 ... computed directly:
    asym = (4 * math.pi * ELL * Q) * (QCH / (4 * math.pi)) ** 2 * 4 * math.pi * (math.pi / 4)
    out["S3"]["fast_control_asymptote"] = dict(predicted=asym, B1_total_R320=fc, ratio=abs(fc) / asym)
    log(f"S3 fast control: |B1_total(R=320)| = {abs(fc):.4f} vs ||F||^2 int c^2 d^3t = {asym:.4f} (ratio {abs(fc)/asym:.4f})")
    ok = out["S1"]["S1_pass"] and out["S2"]["S2_pass"] and out["S3"]["S3_scalar_pass_rules"] and out["S3fast"]["pass"]
    out["outcome"] = "SLOW_SECTOR_FOUND_CONDITION_NEEDED" if ok else "PARTIAL_OR_OTHER (see log)"
    out["runtime_s"] = round(time.time() - t0, 1)
    log("OUTCOME", out["outcome"], f"[{out['runtime_s']} s]")
    json.dump(out, open(os.path.join(HERE, "results156.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log156.txt"), "w").write("\n".join(LOG) + "\n")
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "all":
        run()
    else:
        print(globals()[which]())
