"""Doc 157: does the actual doc 122 deformation have an F-part in dX (is the F-sector tail charge zero)?
Originator: Shawn Dykes.  Criteria: criteria157.json (committed before this file).  Writes results157.json, log157.txt.
Usage: python far157.py [T1|T2|T3|all]"""
import json, math, os, sys, time
import numpy as np
from engine157 import *

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)


def rand_points(n, seed=7):
    rng = np.random.default_rng(seed)
    pts = []
    for _ in range(n):
        x = rng.uniform(0.4, 2.0, 3) * np.array([rng.choice([-1, 1]), rng.choice([-1, 1]), 1.0])
        pts.append(np.concatenate([rng.uniform(-1, 1, 3), x, [rng.uniform(0, 1)]]))
    return pts


# ---------- pointwise algebra ----------
def star_pt(a, k, g):
    gi = np.linalg.inv(g); sq = math.sqrt(abs(np.linalg.det(g)))
    comp, sg = star_table(7, k)
    return sq * sg * (compound(gi, k) @ a)[comp]


def inner(a, b, k, g):
    return float(a @ compound(np.linalg.inv(g), k) @ b)


def nrm(a, k, g):
    return math.sqrt(max(inner(a, a, k, g), 0.0))


_io = {}


def iota(v, a, k):
    """(i_v a)_J = v^i a_{iJ}; a a k-form array in dimension 7"""
    if k not in _io:
        Jl, _, _ = combos(7, k - 1); _, Ik, _ = combos(7, k)
        tab = []
        for J in Jl:
            row = []
            for i in range(7):
                if i in J:
                    row.append((i, None, 0)); continue
                M = tuple(sorted((i,) + J)); row.append((i, Ik[M], perm_sign((i,) + J)))
            tab.append(row)
        _io[k] = tab
    out = np.zeros(len(combos(7, k - 1)[0]))
    for n_, row in enumerate(_io[k]):
        out[n_] = sum(v[i] * s * a[idx] for (i, idx, s) in row if idx is not None)
    return out


def phi_psi(p):
    g = g_7(p)
    phi0 = form_from_terms(7, 3, [(1.0, (0, 1, 2))])
    ph1 = []
    for a in range(3):
        for (cf, ind) in omega_terms(a, 3):
            ph1.append((cf, (a,) + ind))
    phi1 = form_from_terms(7, 3, ph1)
    phi = phi0(p) + phi1(p)
    return phi, star_pt(phi, 3, g), g


LAM7 = form_from_terms(7, 1, lam_terms(3))
F7f = ENG7.d(LAM7, 1)                      # F as a 7D 2-form (only TN indices), engine d of V^-1 eta


def dt(i):
    a = np.zeros(7); a[i] = 1.0; return a


def eta_F(p, avec):
    F = F7f(p)
    out = np.zeros(35)
    for i in range(3):
        out += avec[i] * wedge(dt(i), 1, F, 2, 7)
    return out


def proj_span(basis, target, k, g):
    """orthogonal projection of target onto span(basis) in the g-inner product; returns (projection, coefficient vector)"""
    G = np.array([[inner(b1, b2, k, g) for b2 in basis] for b1 in basis])
    rhs = np.array([inner(b, target, k, g) for b in basis])
    c = np.linalg.lstsq(G, rhs, rcond=None)[0]
    return sum(ci * b for ci, b in zip(c, basis)), c


# ============================ T1 ============================
def T1():
    out = {}
    pts = rand_points(4, seed=21)
    rows = []
    for p in pts:
        phi, psi, g = phi_psi(p)
        E = np.eye(7)
        B7_3 = [iota(E[j], psi, 4) for j in range(7)]           # Lambda^3_7 = {i_v psi}
        B7_2 = [iota(E[j], phi, 3) for j in range(7)]           # Lambda^2_7 = {i_v phi}
        F = F7f(p); nF = nrm(F, 2, g)
        r = {}
        # way 1: projections
        pF7, _ = proj_span(B7_2, F, 2, g); r["F_pi7_over_F"] = nrm(pF7, 2, g) / nF
        etas = [eta_F(p, a) for a in (np.array([1.0, 0, 0]), np.array([0.3, -0.7, 0.5]))]
        r["etaF_pi1_over_eta"] = max(abs(inner(e, phi, 3, g)) / (nrm(e, 3, g) * nrm(phi, 3, g)) for e in etas)
        r["etaF_pi7_over_eta"] = max(nrm(proj_span(B7_3, e, 3, g)[0], 3, g) / nrm(e, 3, g) for e in etas)
        d123 = wedge(wedge(wedge(dt(0), 1, dt(1), 1, 7), 2, dt(2), 1, 7), 3, F, 2, 7)       # dt123 ^ F, a 5-form
        B7_5 = [wedge(dt(j), 1, psi, 4, 7) for j in range(7)]                              # Lambda^5_7 = {theta ^ psi}
        r["dt123F_pi7_over_zeta"] = nrm(proj_span(B7_5, d123, 5, g)[0], 5, g) / nrm(d123, 5, g)
        # xi = *(theta ^ psi) for a random covector theta (xi in Lambda^2_7): F-component pointwise
        th = np.random.default_rng(5).normal(size=7)
        xi = star_pt(wedge(th, 1, psi, 4, 7), 5, g)
        r["xi_dot_F_over_norms"] = abs(inner(xi, F, 2, g)) / (nrm(xi, 2, g) * nF)
        r["xi_pi7_over_xi"] = nrm(proj_span(B7_2, xi, 2, g)[0], 2, g) / nrm(xi, 2, g)
        # way 2: eigenvalue / wedge characterisations
        op = lambda b: star_pt(wedge(phi, 3, b, 2, 7), 5, g)          # beta -> *(phi ^ beta): +2 on 7, -1 on 14
        r["way2_F_eig_minus1_dev"] = float(np.max(np.abs(op(F) + F)) / np.max(np.abs(F)))
        r["way2_xi_eig_plus2_dev"] = float(np.max(np.abs(op(xi) - 2 * xi)) / np.max(np.abs(xi)))
        r["way2_etaF_wedge_phi"] = max(float(np.max(np.abs(wedge(e, 3, phi, 3, 7)))) / float(np.max(np.abs(e))) for e in etas)
        r["way2_etaF_wedge_psi"] = max(float(np.max(np.abs(wedge(e, 3, psi, 4, 7)))) / float(np.max(np.abs(e))) for e in etas)
        r["way2_dt123F_star_is_in_14_dev"] = float(np.max(np.abs(op(star_pt(d123, 5, g)) + star_pt(d123, 5, g))) / np.max(np.abs(star_pt(d123, 5, g))))
        # controls with known answer
        c = {}
        c["phi_pi1_over_phi"] = abs(inner(phi, phi, 3, g)) / (nrm(phi, 3, g) ** 2)           # = 1
        c["phi_pi7_over_phi"] = nrm(proj_span(B7_3, phi, 3, g)[0], 3, g) / nrm(phi, 3, g)   # = 0
        v = np.random.default_rng(6).normal(size=7); ivpsi = iota(v, psi, 4)
        c["ivpsi_pi7_over"] = nrm(proj_span(B7_3, ivpsi, 3, g)[0], 3, g) / nrm(ivpsi, 3, g)  # = 1
        ivphi = iota(v, phi, 3)
        c["ivphi_eig_plus2_dev"] = float(np.max(np.abs(op(ivphi) - 2 * ivphi)) / np.max(np.abs(ivphi)))
        c["ivphi_fails_14_test"] = float(np.max(np.abs(op(ivphi) + ivphi)) / np.max(np.abs(ivphi)))   # must be large
        # controls that must differ
        om1 = form_from_terms(7, 2, omega_terms(0, 3))(p)
        c["omega1_pi7_over_omega1"] = nrm(proj_span(B7_2, om1, 2, g)[0], 2, g) / nrm(om1, 2, g)
        t1w2 = wedge(dt(0), 1, form_from_terms(7, 2, omega_terms(1, 3))(p), 2, 7)
        c["dt1_omega2_pi7_over"] = nrm(proj_span(B7_3, t1w2, 3, g)[0], 3, g) / nrm(t1w2, 3, g)
        c["dt1_omega2_wedge_phi_max"] = float(np.max(np.abs(wedge(t1w2, 3, phi, 3, 7))))
        r["controls"] = c
        rows.append(r)
    keys = [k for k in rows[0] if k != "controls"]
    out["worst_over_points"] = {k: max(abs(r[k]) for r in rows) for k in keys}
    out["controls_worst"] = {k: (min if k in ("omega1_pi7_over_omega1", "dt1_omega2_pi7_over", "ivphi_fails_14_test", "ivpsi_pi7_over", "phi_pi1_over_phi", "dt1_omega2_wedge_phi_max") else max)(r["controls"][k] for r in rows)
                             for k in rows[0]["controls"]}
    w, c = out["worst_over_points"], out["controls_worst"]
    log("T1 way1 (projections): |pi7(F)|/|F| %.1e; eta_F: pi1 %.1e pi7 %.1e; dt123^F pi7-part %.1e; xi.F %.1e"
        % (w["F_pi7_over_F"], w["etaF_pi1_over_eta"], w["etaF_pi7_over_eta"], w["dt123F_pi7_over_zeta"], w["xi_dot_F_over_norms"]))
    log("T1 way2 (eigenvalues/wedges): F eig -1 dev %.1e; xi eig +2 dev %.1e; eta_F^phi %.1e, eta_F^psi %.1e; *(dt123^F) in 14 dev %.1e"
        % (w["way2_F_eig_minus1_dev"], w["way2_xi_eig_plus2_dev"], w["way2_etaF_wedge_phi"], w["way2_etaF_wedge_psi"], w["way2_dt123F_star_is_in_14_dev"]))
    log("T1 controls: " + "; ".join(f"{k} {v:.3g}" for k, v in c.items()))
    ok = (w["F_pi7_over_F"] < 1e-10 and w["etaF_pi1_over_eta"] < 1e-10 and w["etaF_pi7_over_eta"] < 1e-10 and w["dt123F_pi7_over_zeta"] < 1e-10
          and w["xi_dot_F_over_norms"] < 1e-10 and w["way2_F_eig_minus1_dev"] < 1e-10 and w["way2_xi_eig_plus2_dev"] < 1e-10
          and w["way2_etaF_wedge_phi"] < 1e-10 and w["way2_etaF_wedge_psi"] < 1e-10 and w["way2_dt123F_star_is_in_14_dev"] < 1e-10
          and abs(c["phi_pi1_over_phi"] - 1) < 1e-10 and c["phi_pi7_over_phi"] < 1e-10 and abs(c["ivpsi_pi7_over"] - 1) < 1e-10
          and c["ivphi_eig_plus2_dev"] < 1e-10 and c["ivphi_fails_14_test"] > 0.1 and c["omega1_pi7_over_omega1"] > 1e-3
          and c["dt1_omega2_pi7_over"] > 1e-3 and c["dt1_omega2_wedge_phi_max"] > 1e-3)
    out["T1_pass"] = bool(ok); log("T1 pass", ok)
    return out


# ============================ T2 ============================
def metric_from_3form(phit):
    """Joyce: g_ij sqrt(g) = (1/6) i_i phi ^ i_j phi ^ phi (coefficient of dx^1..dx^7); returns g (7x7)."""
    E = np.eye(7)
    io = [iota(E[i], phit, 3) for i in range(7)]
    B = np.zeros((7, 7))
    for i in range(7):
        for j in range(i, 7):
            B[i, j] = B[j, i] = wedge(wedge(io[i], 2, io[j], 2, 7), 4, phit, 3, 7)[0] / 6.0
    sq = np.linalg.det(B) ** (1.0 / 9.0)
    return B / sq, B


def theta_nl(p, phit):
    g, _ = metric_from_3form(phit)
    return star_pt(phit, 3, g)


def theta_prime_numeric(p, eta, h=1e-3):
    phi = phi_psi(p)[0]
    f = lambda e: theta_nl(p, phi + e * eta)
    return (-f(2 * h) + 8 * f(h) - 8 * f(-h) + f(-2 * h)) / (12 * h)


def T2():
    out = {}
    p0 = rand_points(1, seed=33)[0]
    phi, psi, g = phi_psi(p0)
    gJ, B = metric_from_3form(phi)
    out["convention_check_phi"] = dict(metric_rel_err=float(np.max(np.abs(gJ - g)) / np.max(np.abs(g))), detB_positive=bool(np.linalg.det(B) > 0),
                                        theta_phi_vs_psi=float(np.max(np.abs(theta_nl(p0, phi) - psi))))
    log("T2 convention check (Joyce metric from phi): metric rel err %.1e, theta(phi)-psi %.1e" % (out["convention_check_phi"]["metric_rel_err"], out["convention_check_phi"]["theta_phi_vs_psi"]))
    # --- way 1 vs way 2 for Theta' at points: formula -* eta_F versus d/de of the nonlinear Theta
    pts = rand_points(3, seed=34)
    e1 = 0.0
    for p in pts:
        g = g_7(p)
        eta = eta_F(p, np.array([0.4, -0.3, 0.9]))
        th_formula = -star_pt(eta, 3, g)
        th_num = theta_prime_numeric(p, eta)
        e1 = max(e1, float(np.max(np.abs(th_formula - th_num)) / np.max(np.abs(th_formula))))
    out["theta_prime_formula_vs_nonlinear_rel"] = e1
    # control: a parallel-sector 3-form must NOT give -*eta (it has pi1/pi7 parts)
    ctl = 0.0
    for p in pts:
        g = g_7(p)
        etaP = wedge(dt(0), 1, form_from_terms(7, 2, omega_terms(1, 3))(p), 2, 7)
        ctl = max(ctl, float(np.max(np.abs(-star_pt(etaP, 3, g) - theta_prime_numeric(p, etaP))) / np.max(np.abs(star_pt(etaP, 3, g)))))
    out["control_parallel_sector_formula_fails_rel"] = ctl
    log("T2 Theta': formula -*eta vs d/de of nonlinear Theta: rel %.1e (F-sector); control parallel-sector 3-form: -*eta fails by rel %.2f" % (e1, ctl))
    # --- torsion d Theta' for test a = grad exp(-|t|^2), and the controls
    def a_grad(p):
        s2 = float(p[:3] @ p[:3]); return -2 * p[:3] * math.exp(-s2)
    def div_grad(p):
        s2 = float(p[:3] @ p[:3]); return (4 * s2 - 6) * math.exp(-s2)
    def a_curl(p):          # a = (-d2 g, d1 g, 0), g = exp(-|t|^2): div a = 0
        s2 = float(p[:3] @ p[:3]); gg = math.exp(-s2); return np.array([2 * p[1] * gg, -2 * p[0] * gg, 0.0])
    def torsion(avec_fn, nonlinear):
        if nonlinear:
            field = lambda p: theta_prime_numeric(p, eta_F(p, avec_fn(p)), h=2e-3)
        else:
            field = lambda p: -star_pt(eta_F(p, avec_fn(p)), 3, g_7(p))
        return ENG7.d(field, 4)
    d123F = lambda p: wedge(wedge(wedge(dt(0), 1, dt(1), 1, 7), 2, dt(2), 1, 7), 3, F7f(p), 2, 7)
    res = {}
    p = rand_points(1, seed=35)[0]
    g = g_7(p)
    for name, afn, nonlin in (("gradient_a_formula", a_grad, False), ("gradient_a_nonlinear", a_grad, True), ("coclosed_a_control", a_curl, False)):
        t0 = time.time()
        z = torsion(afn, nonlin)(p)
        ref = d123F(p)
        # decompose z = kappa * div a * ref + rest  (least squares on ref)
        kap_num = float(z @ compound(np.linalg.inv(g), 5) @ ref / inner(ref, ref, 5, g))
        rest = z - kap_num * ref
        da = div_grad(p) if "gradient" in name else 0.0
        res[name] = dict(kappa_times_diva=kap_num, diva=da, kappa=(kap_num / da if abs(da) > 1e-12 else None),
                         rest_over_z=float(nrm(rest, 5, g) / max(nrm(z, 5, g), 1e-300)), norm_z=nrm(z, 5, g), seconds=round(time.time() - t0, 1))
    # parallel-sector control: torsion of Theta'(a_i dt^i ^ omega_2) is not along dt123^F
    etaP_fn = lambda p: sum(a_grad(p)[i] * wedge(dt(i), 1, form_from_terms(7, 2, omega_terms(1, 3))(p), 2, 7) for i in range(3))
    zP = ENG7.d(lambda p: theta_prime_numeric(p, etaP_fn(p), h=2e-3), 4)(p)
    ref = d123F(p)
    kP = float(zP @ compound(np.linalg.inv(g), 5) @ ref / inner(ref, ref, 5, g))
    res["parallel_sector_control"] = dict(rest_over_z=float(nrm(zP - kP * ref, 5, g) / nrm(zP, 5, g)), norm_z=nrm(zP, 5, g))
    out["torsion"] = res
    for k, v in res.items():
        log(f"T2 torsion [{k}]: " + ", ".join(f"{a} {b:.4g}" if isinstance(b, float) else f"{a} {b}" for a, b in v.items()))
    ok = (out["convention_check_phi"]["metric_rel_err"] < 1e-10 and out["convention_check_phi"]["theta_phi_vs_psi"] < 1e-10
          and e1 < 1e-6 and ctl > 0.05
          and all(abs(abs(res[k]["kappa"]) - 1) < 1e-4 and res[k]["rest_over_z"] < 1e-5 for k in ("gradient_a_formula", "gradient_a_nonlinear"))
          and res["coclosed_a_control"]["norm_z"] < 1e-6 and res["parallel_sector_control"]["rest_over_z"] > 0.1)
    out["T2_pass"] = bool(ok); log("T2 pass", ok)
    return out


# ============================ T3 ============================
def load122():
    import importlib.util
    spec = importlib.util.spec_from_file_location("corr122", os.path.join(HERE, "..", "doc122", "corr122.py"))
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, os.path.join(HERE, "..", "doc121")); sys.path.insert(0, os.path.join(HERE, "..", "doc122"))
    spec.loader.exec_module(m)
    return m


def T3():
    c122 = load122()
    q = 0.5
    out = {}
    a_disp = np.array([0.0, 0.0, 1.0])
    disp = c122.Q2Q3(a_disp)
    cfg = c122.config(a_disp)
    rng = np.random.default_rng(3)
    planes = {}
    for k in range(3):
        others = [j for j in range(3) if j != k]
        Uk_, pk = cfg[k]
        tj = {j: np.array(disp["bending"][k]["intersection_t"][str(j)]) for j in others}
        Ij = {j: disp["I"][f"{j}->{k}"] for j in others}
        psi = lambda t, Ij=Ij, tj=tj, others=others: -sum(Ij[j] * q / math.sqrt(3) * np.linalg.norm(t - tj[j]) for j in others)
        s_cf = lambda t, Ij=Ij, tj=tj, others=others: sum(Ij[j] * 2 * q / (math.sqrt(3) * np.linalg.norm(t - tj[j])) for j in others)
        # independent geometric source (doc 122): I_jk q / dist(point of L_k, L_j)
        s_geo = lambda t, Ij=Ij, others=others, Uk_=Uk_, pk=pk: sum(Ij[j] * q / c122.dist_to_plane(c122.plane_point(Uk_, pk, t), *cfg[j]) for j in others)
        def grad_psi(t, d=1e-5):
            return np.array([(psi(t + d * e) - psi(t - d * e)) / (2 * d) for e in np.eye(3)])
        def div_a_num(t, d=1e-3):   # divergence of the numerical gradient field
            return sum((grad_psi(t + d * e)[i] - grad_psi(t - d * e)[i]) / (2 * d) for i, e in enumerate(np.eye(3)))
        # F-torsion of corrected deformation: kappa (div a + s), kappa = +1 from T2
        res_geo, res_cf, unbent = 0.0, 0.0, 0.0
        for _ in range(20):
            t = rng.normal(size=3) * 3
            sg = s_geo(t)
            res_geo = max(res_geo, abs(div_a_num(t) + sg) / abs(sg))
            res_cf = max(res_cf, abs(-sum(Ij[j] * q / math.sqrt(3) * 2 / np.linalg.norm(t - tj[j]) for j in others) + s_cf(t)) / abs(s_cf(t)))
            unbent = max(unbent, abs(sg))
        # tail: flux through centred spheres (origin = midpoint of the intersection points), way 2 numeric, way 1 exact
        mid = 0.5 * (tj[others[0]] + tj[others[1]])
        def flux_num(R, centre, fn=None):
            fn = fn or grad_psi
            x, w = np.polynomial.legendre.leggauss(64)   # cos(theta), axisymmetric about t3
            tot = 0.0
            for cth, wv in zip(x, w):
                sth = math.sqrt(1 - cth**2)
                nhat = np.array([sth, 0.0, cth])
                a = fn(centre + R * nhat)
                tot += wv * float(a @ nhat)
            return 2 * math.pi * R**2 * tot
        def flux_exact(R, centre, js):
            # Q = int_B div a = - int_B s ; int_{B_R(c)} 1/|t-t_j| d^3t = 2 pi R^2 - (2 pi/3)|t_j - c|^2 (|t_j - c| < R)
            return -sum(Ij[j] * 2 * q / math.sqrt(3) * (2 * math.pi * R**2 - (2 * math.pi / 3) * float(np.linalg.norm(tj[j] - centre) ** 2)) for j in js)
        Rs = [5.0, 20.0, 100.0, 1000.0]
        Qc = [flux_num(R, mid) for R in Rs]; Qx = [flux_exact(R, mid, others) for R in Rs]
        # controls: single unpaired kink; off-centre sphere
        j0 = others[0]
        psi1 = lambda t, j0=j0: -Ij[j0] * q / math.sqrt(3) * np.linalg.norm(t - tj[j0])
        grad1 = lambda t, psi1=psi1, d=1e-5: np.array([(psi1(t + d * e) - psi1(t - d * e)) / (2 * d) for e in np.eye(3)])
        Q1k = [flux_num(R, mid, grad1) for R in Rs]
        Qoff = [flux_num(R, tj[j0]) for R in Rs]; Qoff_x = [flux_exact(R, tj[j0], others) for R in Rs]
        # dipole tail amplitude: |a| R at R = 1e4 for several polar angles; and exponent
        Rbig = 1e4
        ths = np.array([0.3, 0.6, 0.9, 1.2, 1.5])
        amp = []
        for th in ths:
            nh = np.array([math.sin(th), 0, math.cos(th)])
            a = grad_psi(mid + Rbig * nh, d=1e-2); amp.append(float(np.linalg.norm(a)) * Rbig)
        amp = np.array(amp)
        ratio = amp / np.sin(ths)
        rs = np.array([1e2, 1e3, 1e4]); nh = np.array([math.sin(0.9), 0, math.cos(0.9)])
        gabs = np.array([np.linalg.norm(grad_psi(mid + r * nh, d=1e-2)) for r in rs])
        expo = float(np.polyfit(np.log(rs), np.log(gabs), 1)[0])
        planes[k] = dict(I=Ij, t_jk={str(j): tj[j].tolist() for j in others}, Fx_torsion_rel_residual_geometric_source=res_geo,
                         bending_eq_rel_residual_closed_form=res_cf, max_abs_s_unbent=unbent,
                         flux_centred_numeric=Qc, flux_centred_exact=Qx, flux_single_kink_control=Q1k,
                         flux_offcentre_numeric=Qoff, flux_offcentre_exact=Qoff_x, Rs=Rs,
                         dipole_amp_over_sin_spread=float(ratio.max() / ratio.min() - 1), tail_exponent=expo, amp_R_sin=ratio.tolist())
        log(f"T3 plane {k}: F-torsion residual kappa(div a + s)/s: geometric source {res_geo:.1e} (closed form {res_cf:.1e}); unbent |s| max {unbent:.3f}; "
            f"flux centred (numeric) {', '.join(f'{x:.1e}' for x in Qc)} exact {', '.join(f'{x:.1e}' for x in Qx)}; single-kink control {', '.join(f'{x:.2e}' for x in Q1k)}; "
            f"off-centre numeric {', '.join(f'{x:.3f}' for x in Qoff)} exact {', '.join(f'{x:.3f}' for x in Qoff_x)}; tail exponent {expo:.4f}, |a|R/sin(theta) spread {planes[k]['dipole_amp_over_sin_spread']:.1e}")
    out["planes"] = planes
    undisp = c122.Q2Q3(np.zeros(3))
    out["undisplaced_net_I"] = undisp["net_I"]
    out["controls_122"] = c122.controls()
    log("T3 controls: undisplaced net I (source on each plane) " + ", ".join(f"{v:.1e}" for v in undisp["net_I"].values())
        + f"; SU(2) pair I {out['controls_122']['I_SU2_angles']:.1e}; hexagonal pair I {out['controls_122']['I_hexagonal_pair']:.4f}")
    ok = (all(p["Fx_torsion_rel_residual_geometric_source"] < 1e-4 and p["bending_eq_rel_residual_closed_form"] < 1e-12 and p["max_abs_s_unbent"] > 0.05 for p in planes.values())
          and all(max(abs(x) / abs(y) for x, y in zip(p["flux_centred_numeric"], p["flux_single_kink_control"])) < 1e-8
                  and max(abs(x) / abs(y) for x, y in zip(p["flux_centred_exact"], p["flux_single_kink_control"])) < 1e-8 for p in planes.values())
          and all(abs(p["flux_single_kink_control"][-1]) > 1e3 for p in planes.values())
          and all(max(abs(a - b) / abs(b) for a, b in zip(p["flux_offcentre_numeric"], p["flux_offcentre_exact"])) < 1e-3 and abs(p["flux_offcentre_exact"][-1]) > 0.1 for p in planes.values())
          and all(abs(p["tail_exponent"] + 1) < 0.01 and p["dipole_amp_over_sin_spread"] < 5e-3 for p in planes.values())
          and all(abs(v) < 1e-9 for v in undisp["net_I"].values()) and abs(out["controls_122"]["I_SU2_angles"]) < 1e-12)
    out["T3_pass"] = bool(ok); log("T3 pass", ok)
    return out


def run():
    t0 = time.time()
    out = dict(doc=157, originator="Shawn Dykes")
    out["T1"] = T1(); out["T2"] = T2(); out["T3"] = T3()
    ok = out["T1"]["T1_pass"] and out["T2"]["T2_pass"] and out["T3"]["T3_pass"]
    out["outcome"] = "F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN" if ok else "PARTIAL_OR_OTHER (see log)"
    out["runtime_s"] = round(time.time() - t0, 1)
    log("OUTCOME", out["outcome"], f"[{out['runtime_s']} s]")
    json.dump(out, open(os.path.join(HERE, "results157.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log157.txt"), "w").write("\n".join(LOG) + "\n")
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "all":
        run()
    else:
        print(globals()[which]())
