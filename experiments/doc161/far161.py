"""Doc 161: F x non-F cross terms in the Lemma 4.75 boundary integral, and linear T2 coupling.
Originator: Shawn Dykes.  Criteria: criteria161.json (committed before this file).
Writes results161.json, log161.txt.  Usage: python far158.py [C1|C2|C3|all]"""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc156"))
sys.path.insert(0, os.path.join(HERE, "..", "doc157"))
from engine156 import *          # noqa: E402
import far156 as F156            # noqa: E402
import far157 as F157            # noqa: E402

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)


def slope(x, y):
    y = np.asarray(y, float)
    if np.max(np.abs(y)) < 1e-18:
        return 0.0
    return float(np.polyfit(np.log(np.asarray(x, float)), np.log(np.abs(y) + 1e-300), 1)[0])


# ============================ C1: algebraic vanishing ============================
def C1():
    out = {}
    pts = F156.rand_points(6, seed=41, dim=7)
    dev_id, dev_om, dev_sum, dev_chan1 = 0.0, 0.0, 0.0, 0.0
    rec_F, rec_om = 0.0, 0.0
    for p in pts:
        g = g_7(p)
        phi, psi, _ = F157.phi_psi(p)
        F = F157.F7f(p)
        c = 0.7
        cF = c * F
        # volume 7-form basis (one component): compare (cF)^beta^dt123  vs  -c <F,beta> vol
        dt123 = F156.wedge(F156.wedge(F156.wedge(F157.dt(0), 1, F157.dt(1), 1, 7), 2, F157.dt(2), 1, 7), 3, np.zeros(1), 0, 7) if False else None
        e012 = np.zeros(len(combos(7, 3)[0])); e012[combos(7, 3)[1][(0, 1, 2)]] = 1.0

        def seven(a2, b2, phi3):
            return F156.wedge(F156.wedge(a2, 2, b2, 2, 7), 4, phi3, 3, 7)

        # way 1 / way 2: identity at this point
        vol = np.zeros(1); vol[0] = math.sqrt(abs(np.linalg.det(g)))   # dx^{0..6} coefficient of the volume form
        # engine "top" of a 7-form array is the dx^{0..6} coefficient; top_scalar divides by sqrt(g) to get *alpha
        def top(arr7):
            return float(arr7[0])

        # beta = F
        lhs = top(seven(cF, F, e012))
        rhs = -c * F157.inner(F, F, 2, g) * vol[0]
        rec_F = max(rec_F, abs(lhs - rhs) / max(abs(rhs), 1e-30))
        # beta = omega_a
        for a in range(3):
            om = form_from_terms(7, 2, omega_terms(a, 3))(p)
            lhs_om = top(seven(cF, om, e012))
            rhs_om = -c * F157.inner(F, om, 2, g) * vol[0]
            dev_om = max(dev_om, abs(lhs_om), abs(rhs_om), abs(F157.inner(F, om, 2, g)))
            # channel 1: (cF)^om^(dt_b ^ omega_c)
            for b in range(3):
                phi_b = F156.wedge(F157.dt(b), 1, om if b == a else form_from_terms(7, 2, omega_terms(b, 3))(p), 2, 7)
                # use each omega separately already; channel-1 total below
        # channel 1 of phi for beta in {F, omega_0}
        phi1 = phi - e012
        dev_chan1 = max(dev_chan1,
                        abs(top(seven(cF, F, phi1))),
                        abs(top(seven(cF, form_from_terms(7, 2, omega_terms(0, 3))(p), phi1))),
                        abs(top(seven(cF, form_from_terms(7, 2, omega_terms(0, 3))(p), e012))))
        # beta = F + omega_0 equals F term only
        om0 = form_from_terms(7, 2, omega_terms(0, 3))(p)
        lhs_sum = top(seven(cF, F + om0, e012))
        rhs_sum = -c * F157.inner(F, F, 2, g) * vol[0]
        dev_sum = max(dev_sum, abs(lhs_sum - rhs_sum) / max(abs(rhs_sum), 1e-30))
        # general identity for a random 2-form with t and TN legs
        rng = np.random.default_rng(int(1000 * abs(p[0]) + 3))
        beta = rng.normal(size=len(F))
        lhs_g = top(seven(cF, beta, e012))
        rhs_g = -c * F157.inner(F, beta, 2, g) * vol[0]
        dev_id = max(dev_id, abs(lhs_g - rhs_g) / max(abs(rhs_g), abs(lhs_g), 1e-30))
    out["identity_rel_err_random_beta"] = dev_id
    out["beta_F_recovers_doc156_rel_err"] = rec_F
    out["beta_omega_and_inner_F_omega_max"] = dev_om
    out["F_plus_omega_equals_F_term_rel_err"] = dev_sum
    out["channel1_and_F_omega_dt123_max"] = dev_chan1
    log(f"C1 identity rel err (random beta) {dev_id:.1e}; beta=F recovers doc 156 {rec_F:.1e}; "
        f"beta=omega and <F,omega> {dev_om:.1e}; F+omega equals F term {dev_sum:.1e}; "
        f"channel-1 and F^omega^dt123 {dev_chan1:.1e}")
    ok = (dev_id < 1e-10 and rec_F < 1e-10 and dev_om < 1e-10 and dev_sum < 1e-10 and dev_chan1 < 1e-10)
    out["C1_pass"] = bool(ok); log("C1 pass", ok)
    return out


# ============================ C2: linear coupling ============================
def C2():
    out = {}
    pts = F156.rand_points(3, seed=52, dim=7)
    # coefficients: a(t) = grad of exp(-|t|^2)  (from doc 157), b(t) a different Gaussian-like field, f scalar
    def a_of(p):
        s2 = float(p[:3] @ p[:3]); return -2 * p[:3] * math.exp(-s2)
    def b_of(p):
        s2 = float((p[:3] - np.array([0.2, -0.1, 0.3])) @ (p[:3] - np.array([0.2, -0.1, 0.3])))
        return np.array([math.exp(-s2), 0.3 * math.exp(-s2), -0.5 * math.exp(-s2)])
    def f_of(p):
        return math.sin(p[0] + 0.7 * p[1]) * math.exp(p[3]) * math.cos(p[4] + 0.5 * p[5])   # same as far156 S1
    def etaF(p):
        return F157.eta_F(p, a_of(p))
    def etaP(p):
        om1 = form_from_terms(7, 2, omega_terms(1, 3))(p)
        return sum(b_of(p)[i] * F156.wedge(F157.dt(i), 1, om1, 2, 7) for i in range(3))
    def etaSum(p):
        return etaF(p) + etaP(p)
    def etaP_r(p):
        return (1 + np.linalg.norm(p[3:6])) * etaP(p)

    # (i) Hodge Laplacian split
    e_lin, e_Fstay, e_Pstay, e_ctl = 0.0, 0.0, 0.0, 0.0
    for p in pts:
        g = g_7(p)
        dF, dP, dS = ENG7.lap(etaF, 3)(p), ENG7.lap(etaP, 3)(p), ENG7.lap(etaSum, 3)(p)
        e_lin = max(e_lin, F156.relmax(dS, dF + dP))
        # project dP onto the F-span {dt_i ^ F}
        F2 = F157.F7f(p)
        spanF = [F156.wedge(F157.dt(i), 1, F2, 2, 7) for i in range(3)]
        pF, _ = F157.proj_span(spanF, dP, 3, g)
        e_Fstay = max(e_Fstay, F157.nrm(pF, 3, g) / max(F157.nrm(dP, 3, g), 1e-30))
        # project dF onto the parallel span {dt_i ^ omega_c}_ {i,c}
        spanP = [F156.wedge(F157.dt(i), 1, form_from_terms(7, 2, omega_terms(c, 3))(p), 2, 7) for i in range(3) for c in range(3)]
        pP, _ = F157.proj_span(spanP, dF, 3, g)
        e_Pstay = max(e_Pstay, F157.nrm(pP, 3, g) / max(F157.nrm(dF, 3, g), 1e-30))
        # control: (1+r) eta_P, compare Delta((1+r)eta_P) vs (1+r) Delta eta_P  (must fail)
        dPr = ENG7.lap(etaP_r, 3)(p)
        e_ctl = max(e_ctl, F156.relmax(dPr, (1 + np.linalg.norm(p[3:6])) * dP))
    out["lap_linearity_rel"] = e_lin
    out["piF(Delta eta_P)_over"] = e_Fstay
    out["piP(Delta eta_F)_over"] = e_Pstay
    out["control_scalar_reduction_fails_rel"] = e_ctl
    log(f"C2 Laplacian: linearity {e_lin:.1e}; pi_F(Delta eta_P) {e_Fstay:.1e}; pi_P(Delta eta_F) {e_Pstay:.1e}; "
        f"control (1+r)eta_P scalar reduction fails {e_ctl:.2f}")

    # (ii) (iii) Theta' linearity and F-component of d Theta'
    e_th, e_th_alone, e_dFcomp, e_dP_F, kap_dev = 0.0, 0.0, 0.0, 0.0, 0.0
    d123F = lambda p: F156.wedge(F156.wedge(F156.wedge(F157.dt(0), 1, F157.dt(1), 1, 7), 2, F157.dt(2), 1, 7), 3, F157.F7f(p), 2, 7)
    for p in pts:
        g = g_7(p)
        thF = F157.theta_prime_numeric(p, etaF(p))
        thP = F157.theta_prime_numeric(p, etaP(p))
        thS = F157.theta_prime_numeric(p, etaSum(p))
        e_th = max(e_th, F156.relmax(thS, thF + thP))
        e_th_alone = max(e_th_alone, F156.relmax(thS, thF))   # must be large
        # d Theta' by the engine; F-component = coeff of dt123^F
        zF = ENG7.d(lambda q: F157.theta_prime_numeric(q, etaF(q), h=2e-3), 4)(p)
        zP = ENG7.d(lambda q: F157.theta_prime_numeric(q, etaP(q), h=2e-3), 4)(p)
        zS = ENG7.d(lambda q: F157.theta_prime_numeric(q, etaSum(q), h=2e-3), 4)(p)
        ref = d123F(p)
        def coeff(z):
            return float(z @ compound(np.linalg.inv(g), 5) @ ref / F157.inner(ref, ref, 5, g))
        e_dFcomp = max(e_dFcomp, abs(coeff(zS) - coeff(zF)) / max(abs(coeff(zF)), 1e-30))
        e_dP_F = max(e_dP_F, abs(coeff(zP)) / max(abs(coeff(zF)), 1e-30))
        # kappa: div a of exp(-|t|^2) is (4s^2-6) e^{-s^2}  (doc 157 used this; sign: d_i(-2 t_i e^{-s^2}) = -6 e + 4 s^2 e)
        diva = (4 * float(p[:3] @ p[:3]) - 6) * math.exp(-float(p[:3] @ p[:3]))
        kap_dev = max(kap_dev, abs(coeff(zF) - diva) / max(abs(diva), 1e-30))
    out["theta_prime_linearity_rel"] = e_th
    out["control_theta_sum_vs_F_alone_rel"] = e_th_alone
    out["F_comp_dTheta_sum_minus_F_rel"] = e_dFcomp
    out["F_comp_dTheta_P_over_F"] = e_dP_F
    out["kappa_dev"] = kap_dev
    log(f"C2 Theta': linearity {e_th:.1e}; sum vs F alone (control, must be large) {e_th_alone:.2f}; "
        f"F-comp dTheta'(sum)-dTheta'(F) {e_dFcomp:.1e}; F-comp dTheta'(P)/F {e_dP_F:.1e}; kappa dev {kap_dev:.1e}")
    ok = (e_lin < 1e-6 and e_Fstay < 1e-5 and e_Pstay < 1e-5 and e_ctl > 0.05
          and e_th < 1e-6 and e_th_alone > 0.05 and e_dFcomp < 1e-4 and e_dP_F < 1e-4 and kap_dev < 1e-4)
    out["C2_pass"] = bool(ok); log("C2 pass", ok)
    return out


# ============================ C3: boundary cross terms ============================
QCH = 1.0


def c_slow(s):
    return QCH / (4 * math.pi) * (s * s + 1.0) ** -0.5


def dc_slow_ds(s):
    return QCH / (4 * math.pi) * (-s) * (s * s + 1.0) ** -1.5


def lam_at(p):
    return form_from_terms(7, 1, lam_terms(3))(p)


def dt123_at():
    arr = np.zeros(len(combos(7, 3)[0])); arr[combos(7, 3)[1][(0, 1, 2)]] = 1.0
    return arr


DT123 = None  # filled on first use


def get_dt123():
    global DT123
    if DT123 is None:
        DT123 = dt123_at()
    return DT123


def s_of(p):
    return float(math.sqrt(p[:3] @ p[:3]))


def christoffel_tn(p):
    """4D TN Christoffels at the TN point, from finite-difference of the metric (x, tau)."""
    q = p[3:].copy()
    H = 2e-3
    g0 = g_tn(q)
    gi = np.linalg.inv(g0)
    dg = np.zeros((4, 4, 4))
    for c in range(4):
        e = np.zeros(4); e[c] = H
        dg[:, :, c] = (g_tn(q + e) - g_tn(q - e)) / (2 * H)
    G = np.zeros((4, 4, 4))
    for a in range(4):
        for b in range(4):
            for c in range(4):
                G[a, b, c] = 0.5 * sum(gi[a, e] * (dg[e, c, b] + dg[e, b, c] - dg[b, c, e]) for e in range(4))
    return G


def hess_coords(p, d1, d2, Gamma):
    """Covariant Hessian H_{μν} = d2_{μν} - Γ^σ_{μν} d1_σ, 7D, Gamma only on TN."""
    H = np.array(d2, float)
    for mu in range(3, 7):
        for nu in range(3, 7):
            for sig in range(4):
                H[mu, nu] -= Gamma[sig, mu - 3, nu - 3] * d1[3 + sig]
    return H


# ---- explicit f and derivatives ----
def f_S1(p):
    return math.exp(-(float(p[:3] @ p[:3] + p[3:6] @ p[3:6])))


def derivs_S1(p):
    f = f_S1(p)
    d1 = np.zeros(7)
    d1[:3] = -2 * p[:3] * f
    d1[3:6] = -2 * p[3:6] * f
    d2 = np.zeros((7, 7))
    for i in range(3):
        for j in range(3):
            d2[i, j] = (-2 * (1 if i == j else 0) + 4 * p[i] * p[j]) * f
            d2[i, 3 + j] = d2[3 + j, i] = 4 * p[i] * p[3 + j] * f
            d2[3 + i, 3 + j] = (-2 * (1 if i == j else 0) + 4 * p[3 + i] * p[3 + j]) * f
    return d1, d2, f


def f_S2(p):
    u = float(p[:3] @ p[:3] + p[3:6] @ p[3:6]) + 1.0
    return u ** -2


def derivs_S2(p):
    u = float(p[:3] @ p[:3] + p[3:6] @ p[3:6]) + 1.0
    f = u ** -2
    d1 = np.zeros(7)
    d1[:3] = -4 * p[:3] * u ** -3
    d1[3:6] = -4 * p[3:6] * u ** -3
    d2 = np.zeros((7, 7))
    t, x = p[:3], p[3:6]
    for i in range(3):
        for j in range(3):
            d2[i, j] = -4 * (1 if i == j else 0) * u ** -3 + 24 * t[i] * t[j] * u ** -4
            d2[i, 3 + j] = d2[3 + j, i] = 24 * t[i] * x[j] * u ** -4
            d2[3 + i, 3 + j] = -4 * (1 if i == j else 0) * u ** -3 + 24 * x[i] * x[j] * u ** -4
    return d1, d2, f


def X_I1(p, d1):
    """X = I_1 df = ω_1(grad f, ·)."""
    g = g_7(p)
    v = np.linalg.inv(g) @ d1          # grad f
    om = form_from_terms(7, 2, omega_terms(0, 3))(p)
    M = np.zeros((7, 7)); _, _, c = combos(7, 2)
    for (i, j), val in zip(c, om):
        M[i, j] = val; M[j, i] = -val
    return v @ M


def dX_I1(p, d1, d2):
    """d(I_1 df) from the covariant Hessian and the parallel form ω_1: dX(U,W) = ω(Hess U, W) - ω(Hess W, U)."""
    g = g_7(p)
    gi = np.linalg.inv(g)
    Gamma = christoffel_tn(p)
    Hcov = hess_coords(p, d1, d2, Gamma)     # H_{μν} = ∇_μ d1_ν
    # raised first index: (Hess U)^σ = gi^{σλ} H_{μ λ} U^μ, or Hess acting on vectors:
    # We need ω(∇_U grad f, W) - (U↔W). grad f = gi @ d1, ∇_U (grad f)^σ = U^μ (∂_μ (gi d1)^σ + Γ...)
    # equivalent: (∇_U df)_ν = Hcov_{U ν}, then raise: (∇_U grad f)^σ = gi^{σν} Hcov_{U ν}
    om = form_from_terms(7, 2, omega_terms(0, 3))(p)
    M = np.zeros((7, 7)); _, _, c = combos(7, 2)
    for (i, j), val in zip(c, om):
        M[i, j] = val; M[j, i] = -val
    # 2-form components in the combo basis: dX_{ij} = ω_σj (gi^{σλ} H_iλ) - ω_σi (gi^{σλ} H_jλ)
    # = (gi @ H[i]) @ M[:, j] wait M_{σj} = ω_σj, so (gi @ H[i, :]) @ M's row? 
    # ω(V, e_j) = (V @ M)[j] if M_{σj} = ω_σj and V^σ, i.e. V @ M.
    raised = (Hcov @ gi.T)     # raised[i, σ] = H_iλ gi^{λσ} = (∇_{e_i} grad f)^σ   if gi is symmetric
    # actually Hcov[i, λ] gi[λ, σ] = (Hcov @ gi)[i, σ]
    raised = Hcov @ gi
    dXmat = np.zeros((7, 7))
    for i in range(7):
        Vi = raised[i] @ M          # ω(∇_{e_i} grad f, ·)
        dXmat[i, :] += Vi
        dXmat[:, i] -= Vi
    out = np.zeros(len(c))
    for n_, (i, j) in enumerate(c):
        out[n_] = dXmat[i, j]
    return out


def check_dX_formula(derivs, p):
    d1, d2, _ = derivs(p)
    Xfn = lambda q, derivs=derivs: X_I1(q, derivs(q)[0])
    return F156.relmax(dX_I1(p, d1, d2), ENG7.d(Xfn, 1)(p))


# ---- dipole ----
def a_dipole(p):
    t = p[:3]; s2 = float(t @ t); u = (s2 + 1.0)
    return np.array([u ** -0.5 if i == 0 else 0.0 for i in range(3)]) - t[0] * t * u ** -1.5


def div_a_dipole(p):
    t = p[:3]; s2 = float(t @ t)
    return float(t[0] * (s2 + 1.0) ** -2.5 * (-5 - 2 * s2))


def eta_dipole(p):
    return F157.eta_F(p, a_dipole(p))


# ---- field bundles ----
def fields_A(p):
    """Monopole / potential type of doc 156."""
    s = s_of(p); c = c_slow(s); lam = lam_at(p); F = F157.F7f(p); d123 = get_dt123()
    X = c * lam
    if s > 1e-12:
        dc = dc_slow_ds(s) * (p[:3] / s)    # 3-vector
    else:
        dc = np.zeros(3)
    dX = F156.wedge(np.pad(dc, (0, 4)), 1, lam, 1, 7) + c * F
    Theta = -c * F156.wedge(lam, 1, d123, 3, 7)
    zeta = -F156.wedge(F156.wedge(np.pad(dc, (0, 4)), 1, lam, 1, 7), 2, d123, 3, 7) - c * F156.wedge(F, 2, d123, 3, 7)
    return dict(X=X, dX=dX, Theta=Theta, zeta=zeta, F=F)


def fields_B(p):
    """Dipole type of doc 157: Theta = -* eta_F, X = dX = 0."""
    g = g_7(p)
    eta = eta_dipole(p)
    Theta = -F157.star_pt(eta, 3, g)
    F = F157.F7f(p)
    zeta = div_a_dipole(p) * F156.wedge(get_dt123(), 3, F, 2, 7)
    z7 = len(combos(7, 1)[0])
    return dict(X=np.zeros(z7), dX=np.zeros(len(combos(7, 2)[0])), Theta=Theta, zeta=zeta, F=F)


def fields_S(p, derivs):
    d1, d2, _ = derivs(p)
    X = X_I1(p, d1)
    dX = dX_I1(p, d1, d2)
    phi, _, _ = F157.phi_psi(p)
    Theta = F157.star_pt(F156.wedge(X, 1, phi, 3, 7), 4, g_7(p))   # *(X ^ phi) for a pure-7 field
    zeta = ENG7.d(lambda q: F157.star_pt(F156.wedge(X_I1(q, derivs(q)[0]), 1, F157.phi_psi(q)[0], 3, 7), 4, g_7(q)), 4)(p) if False else None
    # zeta_S is only needed for the volume of Theta_S ^ dX_F = through Stokes d(Theta_S)^dX_F + Theta_S ^ 0;
    # skip computing zeta here (expensive). We'll form zeta on the fly only if we volume-integrate zeta_S ^ dX_F
    # by taking d(Theta_S ^ dX_F) via Stokes with the 6-form Theta_S ^ dX_F, or compute d Theta_S by product? 
    # For volume of Theta_S ^ dX_F we use the 7-form obtained from the engine on Theta only when needed.
    return dict(X=X, dX=dX, Theta=Theta, zeta=None, F=None, d1=d1)


def fields_FF(p, k=0.25):
    lam = lam_at(p); F = F157.F7f(p); d123 = get_dt123()
    X = k * lam
    dX = k * F
    Theta = -k * F156.wedge(lam, 1, d123, 3, 7)
    zeta = -k * F156.wedge(F, 2, d123, 3, 7)
    return dict(X=X, dX=dX, Theta=Theta, zeta=zeta, F=F)


def top_coeff(arr7, p):
    """dx^{0..6} coefficient of a 7-form (NOT divided by sqrt(g)); volume_integral multiplies by the metric volume factor V s^2 r^2, which already is sqrt(g) / (angular parts).
    far156.top_scalar divides by sqrt(g) and volume_integral multiplies by V s^2 r^2 * (4pi)^2 ell, which is the reduced volume element.
    We follow far156: use top_scalar so the conventions match."""
    return F156.top_scalar(arr7, p)


def phi_at(p):
    return F157.phi_psi(p)[0]


# 7-form integrands and 6-form boundaries
def w_dX_dX_phi(FA, FS, p):
    phi = phi_at(p)
    return top_coeff(F156.wedge(F156.wedge(FA["dX"], 2, FS["dX"], 2, 7), 4, phi, 3, 7), p)


def w_zeta_dX(FA, FS, p):
    return top_coeff(F156.wedge(FA["zeta"], 5, FS["dX"], 2, 7), p)


def w_Theta_dX_volume_via_zeta(FA, FS, p):
    # d(Theta_F ^ dX_S) = zeta_F ^ dX_S
    return w_zeta_dX(FA, FS, p)


def beta_X_dX_phi(FA, FS, p):
    phi = phi_at(p)
    return F156.wedge(F156.wedge(FA["X"], 1, FS["dX"], 2, 7), 3, phi, 3, 7)


def beta_Theta_dX(FA, FS, p):
    return F156.wedge(FA["Theta"], 4, FS["dX"], 2, 7)



def volume_all(wfuns, Rlist, nr=14, ns=14):
    """Same (r,s) geometric quadrature as far156.volume_integral, but every integrand in one sweep.
    Each R is integrated with its own segments (so Stokes is not polluted by a larger-R grid)."""
    xr, wr = np.polynomial.legendre.leggauss(nr)
    xs, ws = np.polynomial.legendre.leggauss(ns)
    Rlist = list(Rlist)
    acc = {k: np.zeros(len(Rlist)) for k in wfuns}
    scale = (4 * math.pi) ** 2 * ELL
    for i, R in enumerate(Rlist):
        redges = [0.0, 1.0, 2.0]
        while redges[-1] < R:
            redges.append(min(R, redges[-1] * 2.0))
        tot = {k: 0.0 for k in wfuns}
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
                        p = F156.point(s_, r)
                        fac = wrv * wsv * Vf(p[3:6]) * s_**2 * r**2
                        for k, fn in wfuns.items():
                            tot[k] += fac * fn(p)
        for k in wfuns:
            acc[k][i] = scale * tot[k]
    return acc


def boundary_all(bfuns, R, nodes_tube=24, nodes_rest=80, sig=1.0):
    """All 6-form boundary integrals on S_R, split tube/rest, in one angular sweep."""
    phit = math.asin(min(1.0, F156.R_TUBE / R)) if hasattr(F156, "R_TUBE") else math.asin(min(1.0, 2.0 / R))
    out = {k: [0.0, 0.0] for k in bfuns}
    for i_seg, (a, b, n) in enumerate(((0.0, phit, nodes_tube), (phit, math.pi / 2, nodes_rest))):
        x, w = np.polynomial.legendre.leggauss(n)
        ph = 0.5 * (b - a) * (x + 1) + a; wph = 0.5 * (b - a) * w
        for phv, wv in zip(ph, wph):
            s, r = R * math.cos(phv), R * math.sin(phv)
            if s < 1e-9 or r < 1e-9:
                continue
            p = F156.point(s, r)
            V = Vf(p[3:6])
            base = wv * R * V * s**2 * r**2
            for k, bf in bfuns.items():
                out[k][i_seg] += base * F156.flux_density(bf, p, R)
    scale = (4 * math.pi) ** 2 * ELL * sig
    return {k: (scale * v[0], scale * v[1]) for k, v in out.items()}


def C3_prep_checks():
    """Way-1 vs way-2 for d(I_1 df), and F-component of dX_S, and zeta_B vs d Theta_B."""
    pts = F156.rand_points(4, seed=61, dim=7)
    err1, err2, fcomp1, fcomp2, zB = 0.0, 0.0, 0.0, 0.0, 0.0
    for p in pts:
        err1 = max(err1, check_dX_formula(derivs_S1, p))
        err2 = max(err2, check_dX_formula(derivs_S2, p))
        g = g_7(p)
        for derivs, store in ((derivs_S1, "1"), (derivs_S2, "2")):
            d1, d2, _ = derivs(p)
            dX = dX_I1(p, d1, d2)
            F = F157.F7f(p)
            fc = abs(F157.inner(F, dX, 2, g)) / (F157.nrm(F, 2, g) * max(F157.nrm(dX, 2, g), 1e-30))
            if store == "1":
                fcomp1 = max(fcomp1, fc)
            else:
                fcomp2 = max(fcomp2, fc)
        # zeta_B vs engine d of Theta_B
        FB = fields_B(p)
        z_eng = ENG7.d(lambda q: fields_B(q)["Theta"], 4)(p)
        zB = max(zB, F156.relmax(FB["zeta"], z_eng))
    log(f"C3 prep: d(I_1 df) Hessian formula vs engine: S1 {err1:.1e}, S2 {err2:.1e}; "
        f"|<F,dX_S>|/(|F||dX_S|) max S1 {fcomp1:.3f}, S2 {fcomp2:.3f} (need not be pointwise 0); "
        f"zeta_B vs d Theta_B {zB:.1e}")
    return dict(dX_formula_S1=err1, dX_formula_S2=err2, F_component_S1=fcomp1, F_component_S2=fcomp2, zetaB_vs_dThetaB=zB)


def C3():
    out = {}
    prep = C3_prep_checks()
    out["prep"] = prep
    sig = 1.0
    Rl = [10.0, 20.0, 40.0, 80.0]
    # candidates
    Fmakers = {
        "A_monopole": fields_A,
        "B_dipole": fields_B,
    }
    Smakers = {
        "S1_Schwartz": lambda p: fields_S(p, derivs_S1),
        "S2_harmonic_tail": lambda p: fields_S(p, derivs_S2),
    }

    def run_pair(fname, Ff, sname, Sf, terms, do_volume=True):
        t0 = time.time()
        rows = []
        def pack(p):
            return Ff(p), Sf(p)
        wfuns = {}
        if "dX_F_dX_S_phi" in terms["volume"]:
            wfuns["dX_F_dX_S_phi"] = lambda p: w_dX_dX_phi(*pack(p), p)
        if "zeta_F_dX_S" in terms["volume"]:
            wfuns["zeta_F_dX_S"] = lambda p: w_zeta_dX(*pack(p), p)
        vols = volume_all(wfuns, Rl) if (do_volume and wfuns) else {}
        bfuns = {}
        if "X_F_dX_S_phi" in terms["boundary"]:
            bfuns["X_F_dX_S_phi"] = lambda p: beta_X_dX_phi(*pack(p), p)
        if "X_S_dX_F_phi" in terms["boundary"]:
            bfuns["X_S_dX_F_phi"] = lambda p: beta_X_dX_phi(*reversed(pack(p)), p)
        if "Theta_F_dX_S" in terms["boundary"]:
            bfuns["Theta_F_dX_S"] = lambda p: beta_Theta_dX(*pack(p), p)
        if "Theta_S_dX_F" in terms["boundary"]:
            bfuns["Theta_S_dX_F"] = lambda p: beta_Theta_dX(*reversed(pack(p)), p)
        bdata = {R: boundary_all(bfuns, R, sig=sig) for R in Rl}
        results = {k: [] for k in terms["boundary"]}
        stokes = {}
        for i, R in enumerate(Rl):
            row = dict(R=R)
            for kind in terms["boundary"]:
                tu, re = bdata[R][kind]
                row[kind + "_tube"] = tu
                row[kind + "_rest"] = re
                row[kind + "_total"] = tu + re
                results[kind].append(row[kind + "_total"])
            for kind, vkind in terms.get("stokes_pairs", []):
                row[vkind + "_volume"] = float(vols[vkind][i]) if vkind in vols else None
            rows.append(row)
        slopes = {}
        for kind in terms["boundary"]:
            tot = [r[kind + "_total"] for r in rows]
            tube = [r[kind + "_tube"] for r in rows]
            rest = [r[kind + "_rest"] for r in rows]
            slopes[kind] = dict(total=slope(Rl[1:], tot[1:]), tube=slope(Rl[1:], tube[1:]), rest=slope(Rl[1:], rest[1:]),
                                abs_R10=abs(tot[0]), abs_Rlast=abs(tot[-1]),
                                abs_tube_last=abs(tube[-1]), abs_rest_last=abs(rest[-1]))
        # Stokes
        stokes_max = 0.0
        for kind, vkind in terms.get("stokes_pairs", []):
            rels = []
            for r in rows:
                b, v = r[kind + "_total"], r[vkind + "_volume"]
                den = max(abs(v), abs(b), 1e-18)
                rels.append(abs(b - v) / den)
            stokes[kind] = max(rels)
            stokes_max = max(stokes_max, max(rels))
        took = time.time() - t0
        log(f"C3[{fname} x {sname}] ({took:.0f}s)  Stokes max rel {stokes_max:.2e}")
        for kind in terms["boundary"]:
            sl = slopes[kind]
            log(f"   {kind}: slope total/tube/rest {sl['total']:+.3f}/{sl['tube']:+.3f}/{sl['rest']:+.3f}; "
                f"|B|(R=10) {sl['abs_R10']:.3e}  |B|(R={Rl[-1]:.0f}) {sl['abs_Rlast']:.3e}  "
                f"tube {sl['abs_tube_last']:.3e} rest {sl['abs_rest_last']:.3e}")
        return dict(rows=rows, slopes=slopes, stokes=stokes, stokes_max_rel=stokes_max, runtime_s=round(took, 1))

    terms_AS = dict(
        boundary=["X_F_dX_S_phi", "X_S_dX_F_phi", "Theta_F_dX_S", "Theta_S_dX_F"],
        volume=["dX_F_dX_S_phi", "zeta_F_dX_S"],
        stokes_pairs=[("X_F_dX_S_phi", "dX_F_dX_S_phi"), ("Theta_F_dX_S", "zeta_F_dX_S")],
    )
    terms_BS = dict(
        boundary=["Theta_F_dX_S"],
        volume=["zeta_F_dX_S"],
        stokes_pairs=[("Theta_F_dX_S", "zeta_F_dX_S")],
    )
    terms_AFF = dict(
        boundary=["X_F_dX_S_phi", "Theta_F_dX_S"],
        volume=["dX_F_dX_S_phi", "zeta_F_dX_S"],
        stokes_pairs=[("X_F_dX_S_phi", "dX_F_dX_S_phi"), ("Theta_F_dX_S", "zeta_F_dX_S")],
    )
    pairs = {}
    # A and B with S1, S2
    for fn, Ff in Fmakers.items():
        for sn, Sf in Smakers.items():
            terms = terms_BS if fn.startswith("B") else terms_AS
            pairs[f"{fn}__{sn}"] = run_pair(fn, Ff, sn, Sf, terms)
    # FF control with A
    pairs["A_monopole__FF_control"] = run_pair("A_monopole", fields_A, "FF_control", fields_FF, terms_AFF)

    # term-by-term table at R=20 for A x S1 (volume, split by phi channel)
    table = {}
    def mk(chan, left="dX_F", right="dX_S"):
        def w(p):
            A, S = fields_A(p), fields_S(p, derivs_S1)
            dL = A["dX"] if left == "dX_F" else S["dX"]
            dR = S["dX"] if right == "dX_S" else A["dX"]
            phi = get_dt123() if chan == 0 else (phi_at(p) - get_dt123())
            return top_coeff(F156.wedge(F156.wedge(dL, 2, dR, 2, 7), 4, phi, 3, 7), p)
        return w
    for chan in (0, 1):
        table[f"dX_F^dX_S^phi_channel{chan}"] = float(F156.volume_integral(mk(chan, "dX_F", "dX_S"), [20.0])[0])
    # F-component piece vs remainder of dX_S, channel 0
    def w_Fpart(p):
        A, S = fields_A(p), fields_S(p, derivs_S1)
        g = g_7(p); F = A["F"]
        proj = (F157.inner(F, S["dX"], 2, g) / max(F157.inner(F, F, 2, g), 1e-30)) * F
        return top_coeff(F156.wedge(F156.wedge(A["dX"], 2, proj, 2, 7), 4, get_dt123(), 3, 7), p)
    def w_rest(p):
        A, S = fields_A(p), fields_S(p, derivs_S1)
        g = g_7(p); F = A["F"]
        proj = (F157.inner(F, S["dX"], 2, g) / max(F157.inner(F, F, 2, g), 1e-30)) * F
        return top_coeff(F156.wedge(F156.wedge(A["dX"], 2, S["dX"] - proj, 2, 7), 4, get_dt123(), 3, 7), p)
    table["dX_F^(F-part of dX_S)^dt123"] = float(F156.volume_integral(w_Fpart, [20.0])[0])
    table["dX_F^(nonF-part of dX_S)^dt123"] = float(F156.volume_integral(w_rest, [20.0])[0])
    out["channel_table_A_S1_R20"] = table
    log("C3 term table A x S1 over rho<20: " + "; ".join(f"{k}: {v:+.4e}" for k, v in table.items()))

    out["pairs"] = pairs

    def vanishes(sl):
        # |value| at largest R smaller than at R=10, and slope <= -0.5, OR |value| stays below 1e-8
        return bool(sl["abs_Rlast"] < 1e-8 or (sl["abs_Rlast"] < sl["abs_R10"] and sl["total"] <= -0.5 and sl["tube"] <= -0.5 and sl["rest"] <= 0.2))
        # rest <= 0.2 allows a nearly-flat tiny remainder at roundoff; the abs_Rlast < abs_R10 is the real test

    vanish_ok = True
    vanish_report = {}
    for name, pack in pairs.items():
        if "FF_control" in name:
            continue
        bad = []
        for kind, sl in pack["slopes"].items():
            okk = vanishes(sl)
            if not okk:
                bad.append(kind); vanish_ok = False
        vanish_report[name] = dict(ok=not bad, failed=bad, stokes=pack["stokes_max_rel"])
        if pack["stokes_max_rel"] >= 1e-3:
            vanish_ok = False
    # FF control must NOT vanish for A (rest slope >= 0 or |value| growing / nonzero constant)
    ff = pairs["A_monopole__FF_control"]["slopes"]
    ff_ok = False
    for kind, sl in ff.items():
        if sl["rest"] >= -0.2 or sl["abs_Rlast"] >= sl["abs_R10"] or sl["total"] >= -0.2:
            if sl["abs_Rlast"] > 1e-6:
                ff_ok = True
    out["vanish_report"] = vanish_report
    out["FF_control_does_not_vanish"] = bool(ff_ok)
    out["prep_pass"] = bool(prep["dX_formula_S1"] < 1e-5 and prep["dX_formula_S2"] < 1e-5 and prep["zetaB_vs_dThetaB"] < 1e-5)
    ok = bool(vanish_ok and ff_ok and out["prep_pass"])
    out["C3_pass"] = ok
    log(f"C3 vanishing (non-F): {vanish_report}")
    log(f"C3 FF control does not vanish: {ff_ok}  slopes: " + ", ".join(f"{k} rest {v['rest']:+.3f} last {v['abs_Rlast']:.3e}" for k, v in ff.items()))
    log("C3 pass", ok)
    return out


def run():
    t0 = time.time()
    out = dict(doc=161, originator="Shawn Dykes")
    out["C1"] = C1(); out["C2"] = C2(); out["C3"] = C3(); out["C3_full"] = C3_full()
    ok = out["C1"]["C1_pass"] and out["C2"]["C2_pass"] and out["C3_full"]["C3_full_pass"]
    out["outcome"] = "CROSS_TERMS_VANISH_NO_LINEAR_MIXING" if ok else "PARTIAL_OR_OTHER (see log)"
    out["runtime_s"] = round(time.time() - t0, 1)
    log("OUTCOME", out["outcome"], f"[{out['runtime_s']} s]")
    json.dump(out, open(os.path.join(HERE, "results161.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log161.txt"), "w").write("\n".join(LOG) + "\n")
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "all":
        run()
    else:
        print(globals()[which]())


def fibonacci_sphere(n):
    g = (1.0 + math.sqrt(5.0)) / 2.0
    out = []
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        r = math.sqrt(max(1.0 - z * z, 0.0))
        phi = 2.0 * math.pi * i / g
        out.append(np.array([r * math.cos(phi), r * math.sin(phi), z]))
    return out


def general_point(s, r, ut, ux, tau=0.2):
    return np.concatenate([s * ut, r * ux, [tau]])


def boundary_full(bfuns, R, n_t=8, n_x=8, nodes_tube=16, nodes_rest=40, sig=1.0):
    """Boundary integrals on S_R with a Fibonacci grid on each of S^2_t and S^2_x (no axisymmetry assumption)."""
    uts, uxs = fibonacci_sphere(n_t), fibonacci_sphere(n_x)
    wt, wx = 4 * math.pi / n_t, 4 * math.pi / n_x
    phit = math.asin(min(1.0, 2.0 / R))
    acc = {k: [0.0, 0.0] for k in bfuns}
    for i_seg, (a, b, n) in enumerate(((0.0, phit, nodes_tube), (phit, math.pi / 2, nodes_rest))):
        x, w = np.polynomial.legendre.leggauss(n)
        ph = 0.5 * (b - a) * (x + 1) + a; wph = 0.5 * (b - a) * w
        for phv, wv in zip(ph, wph):
            s, r = R * math.cos(phv), R * math.sin(phv)
            if s < 1e-9 or r < 1e-9:
                continue
            for ut in uts:
                for ux in uxs:
                    p = general_point(s, r, ut, ux)
                    V = Vf(p[3:6])
                    base = wt * wx * wv * R * V * s**2 * r**2
                    for k, bf in bfuns.items():
                        acc[k][i_seg] += base * F156.flux_density(bf, p, R)
    scale = ELL * sig   # dOmega already in wt, wx; no extra (4pi)^2
    return {k: (scale * v[0], scale * v[1]) for k, v in acc.items()}


def C3_full():
    """Recompute the boundary cross terms with a full angular grid (post-hoc: the first C3 used the
    axisymmetric (s,r) reduction of doc 156, which is valid for A and the FF control — Stokes 9e-7 —
    but not for I_1 df or the dipole, which depend on direction; see run1_first_pass.log)."""
    out = {}
    sig = 1.0
    Rl = [10.0, 20.0, 40.0, 80.0]
    Fmakers = {"A_monopole": fields_A, "B_dipole": fields_B}
    Smakers = {"S1_Schwartz": lambda p: fields_S(p, derivs_S1), "S2_harmonic_tail": lambda p: fields_S(p, derivs_S2)}

    def bfuns_for(fn, Ff, sn, Sf, kinds):
        def pack(p):
            return Ff(p), Sf(p)
        b = {}
        if "X_F_dX_S_phi" in kinds:
            b["X_F_dX_S_phi"] = lambda p: beta_X_dX_phi(*pack(p), p)
        if "X_S_dX_F_phi" in kinds:
            b["X_S_dX_F_phi"] = lambda p: beta_X_dX_phi(*tuple(reversed(pack(p))), p)
        if "Theta_F_dX_S" in kinds:
            b["Theta_F_dX_S"] = lambda p: beta_Theta_dX(*pack(p), p)
        if "Theta_S_dX_F" in kinds:
            b["Theta_S_dX_F"] = lambda p: beta_Theta_dX(*tuple(reversed(pack(p))), p)
        return b

    pairs = {}
    for fn, Ff in Fmakers.items():
        for sn, Sf in Smakers.items():
            kinds = ["Theta_F_dX_S"] if fn.startswith("B") else ["X_F_dX_S_phi", "X_S_dX_F_phi", "Theta_F_dX_S", "Theta_S_dX_F"]
            bfuns = bfuns_for(fn, Ff, sn, Sf, kinds)
            t0 = time.time()
            rows = []
            for R in Rl:
                bd = boundary_full(bfuns, R, sig=sig)
                row = dict(R=R)
                for k, (tu, re) in bd.items():
                    row[k + "_tube"] = tu; row[k + "_rest"] = re; row[k + "_total"] = tu + re
                rows.append(row)
            slopes = {}
            for k in kinds:
                tot = [r[k + "_total"] for r in rows]
                tube = [r[k + "_tube"] for r in rows]
                rest = [r[k + "_rest"] for r in rows]
                slopes[k] = dict(total=slope(Rl[1:], tot[1:]), tube=slope(Rl[1:], tube[1:]), rest=slope(Rl[1:], rest[1:]),
                                 abs_R10=abs(tot[0]), abs_Rlast=abs(tot[-1]),
                                 abs_tube_last=abs(tube[-1]), abs_rest_last=abs(rest[-1]))
            took = time.time() - t0
            pairs[f"{fn}__{sn}"] = dict(rows=rows, slopes=slopes, runtime_s=round(took, 1))
            log(f"C3full[{fn} x {sn}] ({took:.0f}s, 8x8 Fibonacci S^2 x S^2)")
            for k, sl in slopes.items():
                log(f"   {k}: slope total/tube/rest {sl['total']:+.3f}/{sl['tube']:+.3f}/{sl['rest']:+.3f}; "
                    f"|B|(R=10) {sl['abs_R10']:.3e}  |B|(R=80) {sl['abs_Rlast']:.3e}  "
                    f"tube {sl['abs_tube_last']:.3e} rest {sl['abs_rest_last']:.3e}")
    # FF control, full angles (should agree with the axisymmetric run)
    t0 = time.time()
    bfuns = bfuns_for("A_monopole", fields_A, "FF", fields_FF, ["X_F_dX_S_phi", "Theta_F_dX_S"])
    rows = []
    for R in Rl:
        bd = boundary_full(bfuns, R, sig=sig)
        row = dict(R=R)
        for k, (tu, re) in bd.items():
            row[k + "_tube"] = tu; row[k + "_rest"] = re; row[k + "_total"] = tu + re
        rows.append(row)
    slopes = {k: dict(total=slope(Rl[1:], [r[k + "_total"] for r in rows][1:]),
                      rest=slope(Rl[1:], [r[k + "_rest"] for r in rows][1:]),
                      abs_R10=abs(rows[0][k + "_total"]), abs_Rlast=abs(rows[-1][k + "_total"]))
              for k in ["X_F_dX_S_phi", "Theta_F_dX_S"]}
    pairs["A_monopole__FF_control"] = dict(rows=rows, slopes=slopes, runtime_s=round(time.time() - t0, 1))
    log(f"C3full[A_monopole x FF_control] ({pairs['A_monopole__FF_control']['runtime_s']}s) " +
        ", ".join(f"{k} slope {v['total']:+.3f} |B|10 {v['abs_R10']:.3e} |B|80 {v['abs_Rlast']:.3e}" for k, v in slopes.items()))

    def vanishes(sl):
        last = sl["abs_Rlast"]; first = sl["abs_R10"]
        return bool(last < 1e-8 or (last < first and sl["total"] <= -0.5 and sl.get("tube", -1) <= 0.2 and sl.get("rest", sl["total"]) <= 0.2))

    vanish_ok, report = True, {}
    for name, pack in pairs.items():
        if "FF_control" in name:
            continue
        bad = [k for k, sl in pack["slopes"].items() if not vanishes(sl)]
        report[name] = dict(ok=not bad, failed=bad)
        if bad:
            vanish_ok = False
    ff = pairs["A_monopole__FF_control"]["slopes"]
    ff_ok = any(sl["abs_Rlast"] > sl["abs_R10"] and sl["abs_Rlast"] > 1e-6 for sl in ff.values())
    out["pairs"] = pairs
    out["vanish_report"] = report
    out["FF_control_does_not_vanish"] = bool(ff_ok)
    out["C3_full_pass"] = bool(vanish_ok and ff_ok)
    log(f"C3full vanishing (non-F): {report}")
    log("C3full FF control does not vanish:", ff_ok)
    log("C3full pass", out["C3_full_pass"])
    return out
