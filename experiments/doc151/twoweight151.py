"""Doc 151: two-weight (two-speed fading) test on the brane-tube model, and doc 122 Q4 tube boundary terms.
Originator: Shawn Dykes.  Criteria: criteria151.json (committed before this file).  Writes results151.json, log151.txt.
"""
import json, math, os, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
Q = 0.5
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def slope(x, y):
    return float(np.polyfit(np.log(np.asarray(x, float)), np.log(np.abs(np.asarray(y, float))), 1)[0])


# ======================= T1: face roots and the corner rule =======================
# psi(t) on the brane, displacement n(t) = grad psi placed in the normal R^3 (same index).
PROFILES = {
    "m1_translation": (1, lambda t: np.stack([np.ones_like(t[..., 0]), 0 * t[..., 0], 0 * t[..., 0]], -1), True),
    "m2_tilt": (2, lambda t: np.stack([t[..., 1], t[..., 0], 0 * t[..., 0]], -1), True),
    "m3": (3, lambda t: np.stack([t[..., 1] * t[..., 2], t[..., 0] * t[..., 2], t[..., 0] * t[..., 1]], -1), True),
    "control_nonharmonic_t1^4": (None, lambda t: np.stack([4 * t[..., 0] ** 3, 0 * t[..., 0], 0 * t[..., 0]], -1), False),
}


def quad_nodes(nu=160, nc=32, nphi=64):
    xu, wu = np.polynomial.legendre.leggauss(nu)
    u = (xu + 1) * math.pi / 4
    wu = wu * math.pi / 4
    xc, wc = np.polynomial.legendre.leggauss(nc)
    phi = np.arange(nphi) * 2 * math.pi / nphi
    wphi = np.full(nphi, 2 * math.pi / nphi)
    st = np.sqrt(1 - xc**2)
    om = np.stack([np.outer(st, np.cos(phi)).ravel(), np.outer(st, np.sin(phi)).ravel(), np.repeat(xc, nphi)], -1)
    wom = np.outer(wc, wphi).ravel()
    return u, wu, om, wom


NODES = quad_nodes()


def dh_quadrature(t0, y, nfun):
    """delta h = (4q/pi^2) int (y.n(t))/(|t0-t|^2+|y|^2)^3 d^3t, with s = |y| tan u (exact Jacobian -> |y|^-3 sin^2 cos^2)."""
    u, wu, om, wom = NODES
    ay = np.linalg.norm(y)
    s = ay * np.tan(u)
    tot = 0.0
    for ui, wi, si in zip(u, wu, s):
        t = t0[None, :] + si * om
        val = nfun(t) @ y
        tot += wi * math.sin(ui) ** 2 * math.cos(ui) ** 2 * np.dot(wom, val)
    return 4 * Q / math.pi**2 * tot / ay**3


def dh_closed(t0, y, nfun):
    """mean-value closed form, valid for harmonic n: q n(t0).y/|y|^3."""
    return float(Q * nfun(t0[None, :])[0] @ y / np.linalg.norm(y) ** 3)


def T1():
    that = np.array([1.0, 2.0, 3.0]) / math.sqrt(14)
    yhat = np.array([0.6, -0.48, 0.64])
    yhat /= np.linalg.norm(yhat)
    Rs = np.array([10.0, 20.0, 40.0, 80.0, 160.0])
    out = {}
    ok = True
    for name, (m, nf, harmonic) in PROFILES.items():
        face_q, face_c, main_q, main_c = [], [], [], []
        for R in Rs:
            t0, y = R * that, 1.0 * yhat                     # brane face: fixed transverse y
            face_q.append(dh_quadrature(t0, y, nf)); face_c.append(dh_closed(t0, y, nf))
            t0, y = R * that / math.sqrt(2), R * yhat / math.sqrt(2)   # generic (main-face) ray
            main_q.append(dh_quadrature(t0, y, nf)); main_c.append(dh_closed(t0, y, nf))
        face_q, face_c, main_q, main_c = map(np.array, (face_q, face_c, main_q, main_c))
        dev = float(max(np.max(np.abs(face_q - face_c) / np.abs(face_c)), np.max(np.abs(main_q - main_c) / np.abs(main_c))))
        r = dict(mu_quad=slope(Rs, face_q), mu_closed=slope(Rs, face_c), nu_quad=slope(Rs, main_q), nu_closed=slope(Rs, main_c),
                 max_rel_dev_quad_vs_closed=dev)
        if harmonic:
            r["mu_pred"], r["nu_pred"] = m - 1, m - 3
            good = (abs(r["mu_quad"] - (m - 1)) < 0.01 and abs(r["nu_quad"] - (m - 3)) < 0.01 and dev < 1e-6
                    and abs(r["nu_quad"] - (r["mu_quad"] - 2)) < 0.02)
        else:
            good = dev > 1e-2   # the non-harmonic control must break the mean-value closed form
        r["pass_"] = bool(good)
        ok &= good
        log(f"T1[{name}] face mu: quad {r['mu_quad']:.4f} closed {r['mu_closed']:.4f} | main nu: quad {r['nu_quad']:.4f} "
            f"closed {r['nu_closed']:.4f} | quad vs closed max rel {dev:.2e} | pass {good}")
        out[name] = r
    # face root set and window count (analytic): harmonic psi on R^3 of degree m has 2m+1 dims; n = grad psi.
    roots_regular = [m - 1 for m in range(1, 6)]                  # m = 0 (constant psi) gives n = 0
    roots_singular = [-2 - mp for mp in range(0, 4)]              # psi ~ r^{-1-m'} Y_{m'}
    window_mu = (-1.0, 1.0)                                       # from nu in (-3, -1) with nu = mu - 2
    in_window = [mu for mu in roots_regular + roots_singular if window_mu[0] < mu < window_mu[1]]
    dims = {m - 1: 2 * m + 1 for m in range(1, 6)}
    count_per_brane = sum(dims[mu] for mu in in_window if mu in dims)
    gap = (max(roots_singular), min(roots_regular))
    out["roots"] = dict(regular=roots_regular, singular=roots_singular, window_mu=window_mu, in_window=in_window,
                        count_per_brane=count_per_brane, count_total=3 * count_per_brane, gap_free_face_weights=gap)
    okc = in_window == [0] and count_per_brane == 3 and gap == (-2, 0)
    log(f"T1 face roots regular {roots_regular}, singular {roots_singular}; window mu in {window_mu} holds {in_window}; "
        f"modes per brane {count_per_brane}, total {3*count_per_brane} (doc 121: 9); root-free face weights {gap}")
    out["pass_"] = bool(ok and okc)
    return out


# ======================= T2/T3: decaying harmonic functions on R^3 x Taub-NUT =======================
def grid(h0=0.05, core=2.0, ratio=1.02, L=2000.0):
    x = list(np.arange(0, core + 1e-12, h0))
    h = h0
    while x[-1] < L:
        h *= ratio
        x.append(x[-1] + h)
    return np.array(x)


def solve_face(Vfun, sigma=1.0, **gkw):
    s = grid(**gkw)
    r = s.copy()
    Ns, Nr = len(s), len(r)
    sf = np.concatenate([[0.0], 0.5 * (s[1:] + s[:-1]), [s[-1]]])
    rf = np.concatenate([[0.0], 0.5 * (r[1:] + r[:-1]), [r[-1]]])
    ds_c, dr_c = np.diff(sf), np.diff(rf)
    Vr = Vfun(r)
    S, Rr = np.meshgrid(s, r, indexing="ij")
    g = np.exp(-(S**2 + Rr**2) / sigma**2)
    # finite volume for d_s(V r^2 s^2 f_s) + d_r(s^2 r^2 f_r) = -V s^2 r^2 g  (V r^2 -> r^2 + q r at r = 0: fine)
    idx = np.arange(Ns * Nr).reshape(Ns, Nr)
    I, J = np.meshgrid(np.arange(Ns), np.arange(Nr), indexing="ij")
    inner = (I < Ns - 1) & (J < Nr - 1)
    rows, cols, vals = [], [], []
    diag = np.zeros((Ns, Nr))
    VrJ = np.where(np.isfinite(Vr), Vr, 0.0)
    Vr2 = np.where(r > 0, VrJ * r**2, 0.0)
    # s-direction couplings between i and i+1 (face sf[i+1])
    cs = (Vr2[None, :] * (sf[1:-1] ** 2)[:, None] * dr_c[None, :]) / np.diff(s)[:, None]   # shape (Ns-1, Nr)
    cr = ((s**2 * ds_c)[:, None] * (rf[1:-1] ** 2)[None, :]) / np.diff(r)[None, :]        # shape (Ns, Nr-1)
    for (a_i, a_j, b_i, b_j, c) in ((I[:-1, :], J[:-1, :], I[1:, :], J[1:, :], cs), (I[:, :-1], J[:, :-1], I[:, 1:], J[:, 1:], cr)):
        a = idx[a_i, a_j].ravel(); bb = idx[b_i, b_j].ravel(); cc = c.ravel()
        ma = inner[a_i, a_j].ravel(); mb = inner[b_i, b_j].ravel()
        rows += [a[ma], bb[mb]]; cols += [bb[ma], a[mb]]; vals += [cc[ma], cc[mb]]
        np.add.at(diag, (a_i.ravel()[ma], a_j.ravel()[ma]), -cc[ma])
        np.add.at(diag, (b_i.ravel()[mb], b_j.ravel()[mb]), -cc[mb])
    diag = np.where(inner, diag, 1.0)
    diag = np.where(diag == 0, 1.0, diag)
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(Ns * Nr, Ns * Nr))
    msc = (sf[1:] ** 3 - sf[:-1] ** 3) / 3
    mrc = (rf[1:] ** 3 - rf[:-1] ** 3) / 3
    # source with V integrated over r-cells exactly for the q/r part: int V r^2 dr = (rf^3)/3 * c1 + q rf^2/2 * c2
    Vm = Vfun(np.array([1e12]))[0]  # asymptotic constant part (1 for TN/flat, 0 for AC)
    qpart = (Vfun(np.array([1.0]))[0] - Vm)  # coefficient of 1/r
    mVr = Vm * mrc + qpart * (rf[1:] ** 2 - rf[:-1] ** 2) / 2
    src = g * np.outer(msc, mVr)
    b = np.where(inner, -src, 0.0).ravel()
    f = spla.spsolve(A.tocsc(), b).reshape(Ns, Nr)
    QV = (4 * math.pi) ** 2 * float(np.sum(src))
    return dict(s=s, r=r, f=f, QV=QV)


def flat_exact(D, sigma=1.0, n=20000):
    """Shell theorem in R^6 for the Gaussian source: f = (1/4pi^3)[D^-4 int_{|x|<D} g + int_{|x|>D} g |x|^-4]."""
    A6 = math.pi**3
    out = []
    for d in np.atleast_1d(D):
        x1 = np.linspace(0, d, n); x2 = np.linspace(d, d + 12 * sigma, n)
        g1 = np.exp(-x1**2 / sigma**2) * A6 * x1**5
        g2 = np.exp(-x2**2 / sigma**2) * A6 * x2
        out.append((np.trapezoid(g1, x1) / d**4 + np.trapezoid(g2, x2)) / (4 * math.pi**3))
    return np.array(out)


def T2T3():
    res = {}
    Vs = {"TN_V=1+q/r": lambda r: 1 + Q / np.maximum(r, 1e-300),
          "flat_control_V=1": lambda r: np.ones_like(r),
          "AC_control_V=q/r": lambda r: Q / np.maximum(r, 1e-300)}
    Ds = np.array([20.0, 30.0, 45.0, 67.5, 100.0])
    ok = True
    for name, Vf in Vs.items():
        t0 = time.time()
        # added after the first run (disclosed): for the AC control the transverse R^4 radius is sqrt(4 q r), so the
        # far wall at r = 2000 sits at R^7 distance ~63, closer than the face points (s up to 100); move it to 2e5.
        sol = solve_face(Vf, L=(2e5 if name.startswith("AC") else 2000.0))
        s, r, f = sol["s"], sol["r"], sol["f"]
        it = RegularGridInterpolator((s, r), f, method="cubic")
        rays = {"face_r=0.5": np.stack([Ds, np.full_like(Ds, 0.5)], -1),
                "face_r=1.5": np.stack([Ds, np.full_like(Ds, 1.5)], -1),
                "diagonal": np.stack([Ds / math.sqrt(2), Ds / math.sqrt(2)], -1),
                "transverse_s=0": np.stack([np.zeros_like(Ds), Ds], -1)}
        pred = sol["QV"] / (4 * math.pi**3 * Ds**4)
        r_out = dict(QV=sol["QV"], n_unknowns=int(f.size), runtime_s=round(time.time() - t0, 1))
        for rn, pts in rays.items():
            vals = it(pts)
            r_out[rn] = dict(slope=slope(Ds, vals), ratio_to_gauss_law=(vals / pred).tolist())
        if name.startswith("TN"):
            # extra, not pre-registered (disclosed): larger D to see whether the face/transverse ratio drifts to 1
            Dx = np.array([100.0, 150.0, 225.0, 300.0])
            px = sol["QV"] / (4 * math.pi**3 * Dx**4)
            r_out["extended_D"] = Dx.tolist()
            for rn, pts in (("face_r=0.5", np.stack([Dx, np.full_like(Dx, 0.5)], -1)), ("transverse_s=0", np.stack([0 * Dx, Dx], -1))):
                r_out["extended_ratio_" + rn] = (it(pts) / px).tolist()
            log("T2[TN] extended D 100..300 ratio to Gauss law: face", [round(x, 4) for x in r_out["extended_ratio_face_r=0.5"]],
                "transverse", [round(x, 4) for x in r_out["extended_ratio_transverse_s=0"]])
        if name == "flat_control_V=1":
            ex = flat_exact(Ds)
            vals = it(rays["diagonal"])
            r_out["max_rel_err_vs_exact"] = float(np.max(np.abs(vals - ex) / ex))
        # T3: boundary terms on spheres D: F = (V r^2 s^2 f_s, s^2 r^2 f_r) (4pi)^2 ; B = int f F.n D da
        fs = np.gradient(f, s, axis=0); fr = np.gradient(f, r, axis=1)
        its, itr = RegularGridInterpolator((s, r), fs), RegularGridInterpolator((s, r), fr)
        tube_r = 2.0
        T3 = []
        for D in Ds:
            a = np.linspace(1e-6, math.pi / 2, 20001)
            ps, pr = D * np.cos(a), D * np.sin(a)
            P = np.stack([ps, pr], -1)
            fv, gs, gr = it(P), its(P), itr(P)
            Fn = (4 * math.pi) ** 2 * (Vf(pr) * pr**2 * ps**2 * gs * np.cos(a) + ps**2 * pr**2 * gr * np.sin(a)) * D
            tube = pr < tube_r
            flux = float(np.trapezoid(Fn, a))
            Bt = float(np.trapezoid(np.where(tube, fv * Fn, 0), a))
            Bb = float(np.trapezoid(np.where(~tube, fv * Fn, 0), a))
            T3.append(dict(D=float(D), flux=flux, B_tube=Bt, B_rest=Bb))
        r_out["T3"] = T3
        r_out["T3_slope_tube"] = slope(Ds, [x["B_tube"] for x in T3])
        r_out["T3_slope_rest"] = slope(Ds, [x["B_rest"] for x in T3])
        r_out["T3_flux_over_QV"] = [x["flux"] / -sol["QV"] for x in T3]
        log(f"T2[{name}] QV {sol['QV']:.5f}; slopes: " + ", ".join(f"{k} {r_out[k]['slope']:.3f}" for k in rays)
            + "; ratio to Gauss-law amplitude at D=100: " + ", ".join(f"{k} {r_out[k]['ratio_to_gauss_law'][-1]:.4f}" for k in rays)
            + (f"; flat exact max rel err {r_out['max_rel_err_vs_exact']:.2e}" if 'max_rel_err_vs_exact' in r_out else "")
            + f" [{r_out['runtime_s']} s, {f.size} unknowns]")
        log(f"T3[{name}] f*flux on S_D: tube slope {r_out['T3_slope_tube']:.3f}, rest slope {r_out['T3_slope_rest']:.3f}; "
            f"tube/rest at D=20,100: {T3[0]['B_tube']/T3[0]['B_rest']:.2e}, {T3[-1]['B_tube']/T3[-1]['B_rest']:.2e}; "
            f"flux/(-QV) {', '.join(f'{x:.4f}' for x in r_out['T3_flux_over_QV'])}")
        res[name] = r_out
    tn, fl, ac = res["TN_V=1+q/r"], res["flat_control_V=1"], res["AC_control_V=q/r"]
    t2 = all(abs(tn[k]["slope"] + 4) < 0.05 and abs(tn[k]["ratio_to_gauss_law"][-1] - 1) < 0.03
             for k in ("face_r=0.5", "face_r=1.5", "diagonal", "transverse_s=0"))
    ctl_flat = fl["max_rel_err_vs_exact"] < 0.01 and all(abs(fl[k]["slope"] + 4) < 0.02 for k in ("face_r=0.5", "diagonal", "transverse_s=0"))
    ctl_ac = abs(ac["face_r=0.5"]["slope"] + 5) < 0.2 and abs(ac["transverse_s=0"]["slope"] + 2.5) < 0.2
    t3 = (abs(tn["T3_slope_rest"] + 4) < 0.1 and tn["T3_slope_tube"] < -6.5
          and all(abs(x - 1) < 0.03 for x in tn["T3_flux_over_QV"]))
    res["T2_pass"], res["flat_control_pass"], res["AC_control_pass"], res["T3_pass"] = map(bool, (t2, ctl_flat, ctl_ac, t3))
    log(f"T2 pass {t2} | flat control {ctl_flat} | AC control differs as required {ctl_ac} | T3 pass {t3}")
    return res


def run():
    t0 = time.time()
    out = dict(doc=151, originator="Shawn Dykes")
    out["T1"] = T1()
    out["T2T3"] = T2T3()
    p = out["T1"]["pass_"] and out["T2T3"]["T2_pass"] and out["T2T3"]["T3_pass"] and out["T2T3"]["flat_control_pass"] and out["T2T3"]["AC_control_pass"]
    out["outcome"] = "WINDOW_EXISTS_AND_TUBE_TERMS_VANISH" if p else "SEE_LOG"
    out["runtime_s"] = round(time.time() - t0, 1)
    log("OUTCOME", out["outcome"], "runtime", out["runtime_s"], "s")
    return out


if __name__ == "__main__":
    r = run()
    json.dump(r, open(os.path.join(HERE, "results151.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log151.txt"), "w").write("\n".join(LOG) + "\n")
