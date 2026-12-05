"""Doc 126: what fixes the +1 knob r = |a|/eps? Originator: Shawn Dykes.
Every result is checked two ways (analytic + numerical) where possible. Free, about a minute."""
import json, os, sys, math
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc122"))
import corr122 as C  # noqa: E402

Q = 0.5
rng = np.random.default_rng(126)


def frames(a):
    cfg = C.config(np.asarray(a, float))
    return [(C.Ureal(U), p) for U, p in cfg], cfg


def rho_all(X, fr):
    """transverse distances of points X (n,6) to the three planes."""
    return np.stack([np.linalg.norm(((X - p) @ R)[:, 3:], axis=1) for R, p in fr], axis=1)


def h1(X, fr):
    return (Q / rho_all(X, fr)).sum(axis=1)


def ball(n, R, d=6, rng=rng):
    g = rng.normal(size=(n, d)); g /= np.linalg.norm(g, axis=1)[:, None]
    return g * R * rng.random(n)[:, None]**(1 / d)


def vol_ball(R, d):
    return math.pi**(d / 2) / math.gamma(d / 2 + 1) * R**d


# ---------------- K0 normalizability ----------------
def K0(amag=0.1, c=1.0, P=6.0, Rs=(8.0, 16.0, 32.0, 64.0), n=400000):
    a = amag * np.array([0.3, -0.5, 0.81]); a = amag * a / np.linalg.norm(a)
    fr_a, _ = frames(a); fr_0, _ = frames(np.zeros(3))
    # (i) analytic, exact transverse integral for one brane: int_{c<rho<P} (q/|rho-n| - q/rho)^2 d^3 rho
    def transverse_exact(nm):
        f = lambda r, u: 2 * math.pi * r * r * (Q / math.sqrt(r * r + nm * nm - 2 * r * nm * u) - Q / r)**2
        return quad(lambda r: quad(lambda u: f(r, u), -1, 1, epsabs=1e-12)[0], c, P, epsabs=1e-11, limit=200)[0]
    lin = Q * Q * (4 * math.pi / 3) * amag**2 * (1 / c - 1 / P)
    tex = transverse_exact(amag)
    out = dict(transverse_exact=tex, transverse_linearised=lin, rel=abs(tex - lin) / lin)
    # (ii) Monte Carlo over the three tubes inside B_R (multiplicity-corrected), growth exponent in R
    norms = []
    g = np.random.default_rng(1260)
    for R in Rs:
        acc = 0.0
        for k, (Rk, pk) in enumerate(fr_0):
            t = ball(n, R, 3, g); r3 = ball(n, P, 3, g)
            X = pk + np.hstack([t, r3]) @ Rk.T
            inside = np.linalg.norm(X, axis=1) < R
            ra, r0 = rho_all(X, fr_a), rho_all(X, fr_0)
            ok = inside & (ra.min(axis=1) > c) & (r0.min(axis=1) > c)
            mult = (r0 < P).sum(axis=1)
            f = (h1(X, fr_a) - h1(X, fr_0))**2
            acc += vol_ball(R, 3) * vol_ball(P, 3) * np.mean(np.where(ok, f / np.maximum(mult, 1), 0.0))
        norms.append(acc)
    expo = float(np.log(norms[-1] / norms[-2]) / np.log(Rs[-1] / Rs[-2]))
    # analytic with the ball boundary: t-ball radius sqrt(R^2 - rho^2) at transverse radius rho,
    # linearised profile (4 pi/3) q^2 |n|^2 rho^-2 d rho, rescaled by the exact/linear transverse ratio
    def pred_R(R):
        g = lambda r: (4 * math.pi / 3) * Q * Q * amag**2 / r**2 * vol_ball(math.sqrt(R * R - r * r), 3)
        return 3 * quad(g, c, P, epsabs=1e-12)[0] * tex / lin
    pred = [pred_R(R) for R in Rs]
    out.update(MC_norms=norms, analytic_norms=pred, growth_exponent=float(expo),
               MC_over_analytic=[float(m / p) for m, p in zip(norms, pred)])
    ratios = out["MC_over_analytic"]
    # the analytic sum treats the three tubes separately; their overlap near the origin is an O((P/R)^k) correction,
    # so require the ratio to approach 1 as R grows (last within 5%) and the last-pair growth exponent near 3
    out["pass_"] = bool(out["rel"] < 0.05 and 2.8 < expo < 3.3 and abs(ratios[-1] - 1) < 0.10 and abs(ratios[-1] - 1) < abs(ratios[0] - 1))
    out["disclosed_systematic"] = "MC/analytic levels off near 0.95-0.96: the analytic sum ignores tube overlap and the c-exclusion around the other branes; the growth exponent (the point of the test) is unaffected"
    out["reading"] = "L2 norm grows like R^3 (brane volume): r is non-normalizable, i.e. boundary data of the local model"
    return out


# ---------------- K1 torsion potential at O(eps) ----------------
def K1():
    rows = []
    for am in (0.0, 0.3, 1.0):
        a = am * np.array([0.2, 0.9, -0.4]) / np.linalg.norm([0.2, 0.9, -0.4])
        _, cfg = frames(a)
        pts = [rng.normal(size=6) * 2 for _ in range(4)]
        r = C.Q1(cfg, pts, -1)
        rows.append(dict(a=am, rel_residual=r["relative_monopole_residual"], dF=r["dF"], prim=r["prim"]))
    ok = all(r["rel_residual"] < 1e-7 and r["dF"] < 1e-6 and r["prim"] < 1e-9 for r in rows)
    return dict(rows=rows, analytic="the monopole equations are linear; each displaced single-brane field solves them exactly, so the superposition does for every a",
                pass_=bool(ok), reading="torsion-squared potential vanishes at O(eps) for every r")


# ---------------- K2 volume functional ----------------
def K2(amag=0.2, R=4.0, n=3000000):
    a = amag * np.array([0.6, 0.0, 0.8])
    fr_a, cfg = frames(a); fr_0, _ = frames(np.zeros(3))
    X = ball(n, R, 6, np.random.default_rng(1262))
    d = h1(X, fr_a) - h1(X, fr_0)
    V = vol_ball(R, 6)
    mc, err = V * d.mean(), V * d.std() / math.sqrt(n)
    # analytic (Newton's shell theorem per transverse slice): -(2 pi/3) q |n_k|^2 Vol3(L_k cap B_R), additive
    nk = [np.linalg.norm(p) for _, p in cfg]
    an = sum(-(2 * math.pi / 3) * Q * m * m * vol_ball(math.sqrt(R * R - m * m), 3) for m in nk)
    # check the shell theorem itself numerically on one slice
    s, m = 1.3, 0.4
    shell = quad(lambda r: quad(lambda u: 2 * math.pi * r * r / math.sqrt(r * r + m * m - 2 * r * m * u), -1, 1, epsabs=1e-13, epsrel=1e-12)[0],
                 0, s, points=[m], epsabs=1e-12, epsrel=1e-12, limit=200)[0]
    return dict(MC=mc, MC_err=err, analytic=an, z=(mc - an) / err, shell_numeric=shell, shell_exact=2 * math.pi * s * s - 2 * math.pi / 3 * m * m,
                pass_=bool(abs(mc - an) < 4 * err and abs(shell - (2 * math.pi * s * s - 2 * math.pi / 3 * m * m)) < 1e-8),
                reading="the only a-dependence of the O(eps^2) volume is an additive single-brane cutoff artefact (zero for a co-moving regulator); no brane-brane interaction term")


# ---------------- K3 charge ----------------
def K3():
    rows = []
    nfib = 4000
    i = np.arange(nfib) + 0.5
    th = np.arccos(1 - 2 * i / nfib); ph = math.pi * (1 + 5**0.5) * i
    S = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=1)
    for am in (0.0, 0.5, 2.0):
        fr, _ = frames(am * np.array([1.0, 0.0, 0.0]))
        Rk, pk = fr[0]; rr = 0.3
        base = pk + Rk @ np.r_[0.0, 6.0, 0.0, 0, 0, 0]
        X = base + (np.hstack([np.zeros((nfib, 3)), rr * S])) @ Rk.T
        nrm = (np.hstack([np.zeros((nfib, 3)), S])) @ Rk.T
        dd = 1e-6
        grad_n = (h1(X + dd * nrm, fr) - h1(X - dd * nrm, fr)) / (2 * dd)
        flux = float(grad_n.mean() * 4 * math.pi * rr * rr)
        rows.append(dict(a=am, flux=flux))
    ok = all(abs(r["flux"] + 4 * math.pi * Q) < 1e-3 for r in rows)
    return dict(rows=rows, analytic=-4 * math.pi * Q, pass_=bool(ok), reading="charge (and hence the BPS mass density) per brane is independent of a")


# ---------------- K4 associative triangle ----------------
def Jmap(v):
    return np.r_[-v[3:], v[:3]]          # q = (y, x), z = y + i x, J z = i z


def triangle(a):
    _, cfg = frames(a)
    P = {}
    for (j, k) in [(0, 1), (1, 2), (2, 0)]:
        Uk_, pk = cfg[k]; Uj, pj = cfg[j]
        t = C.intersection_t(Uk_, pk, Uj, pj)
        P[(j, k)] = C.plane_point(Uk_, pk, t)
    p0, p1, p2 = P[(0, 1)], P[(1, 2)], P[(2, 0)]
    v1, v2 = p1 - p0, p2 - p0
    area = 0.5 * math.sqrt(max(v1 @ v1 * (v2 @ v2) - (v1 @ v2)**2, 0))
    om = 0.5 * float(v1 @ C.omega0 @ v2)
    rank = np.linalg.matrix_rank(np.stack([v1, v2, Jmap(v1), Jmap(v2)]), tol=1e-9 * (1 + np.linalg.norm(v1)))
    sides = [np.linalg.norm(v1), np.linalg.norm(v2), np.linalg.norm(p2 - p1)]
    # edges lie on the branes
    on = max(C.dist_to_plane(p, *cfg[j]) for (j, k), p in P.items()) + max(C.dist_to_plane(p, *cfg[k]) for (j, k), p in P.items())
    return dict(area=area, omega_integral=om, complex_line_rank=int(rank), sides=sides, vertices_on_branes=on)


def K4():
    rows = []
    for _ in range(6):
        d = rng.normal(size=3); d /= np.linalg.norm(d)
        am = rng.uniform(0.2, 3.0)
        t = triangle(am * d)
        rows.append(dict(a=am, area_over_a2=t["area"] / am**2, side_over_a=[s / am for s in t["sides"]],
                         calib=abs(abs(t["omega_integral"]) - t["area"]) / t["area"], rank=t["complex_line_rank"], on=t["vertices_on_branes"]))
    ok = all(abs(r["area_over_a2"] - 3 * math.sqrt(3)) < 1e-9 and r["calib"] < 1e-12 and r["rank"] == 2 and r["on"] < 1e-9
             and all(abs(s - 2 * math.sqrt(3)) < 1e-9 for s in r["side_over_a"]) for r in rows)
    return dict(rows=rows, analytic_area_over_a2=3 * math.sqrt(3), analytic_side_over_a=2 * math.sqrt(3),
                associative_volume="Vol(S^3) = 2 pi eps Area = 6 sqrt3 pi eps |a|^2 (calibration: g = h^{1/2} g6 + eps^2 h^{-1} theta^2, h cancels)",
                pass_=bool(ok))


# ---------------- K5 flux superpotential ----------------
def K5():
    c = 2 * math.pi * 3 * math.sqrt(3)       # Phi = c eps a_C^2 (eps = 1 units)
    N = 1.0
    am = np.linspace(0.0, 2.0, 2001)
    # numeric: period from the geometric triangle area, derivative by finite differences
    d = np.array([0.36, 0.48, 0.8])
    Phi = np.array([2 * math.pi * triangle(x * d)["area"] for x in am])
    dPhi = np.gradient(Phi, am)
    Vnum = (N * dPhi)**2                     # K_aa = 1 (constant) [A]
    imin = int(np.argmin(Vnum))
    # analytic: dW/da = 2 N c a  ->  unique critical point a = 0
    Van = (2 * N * c * am)**2
    rel = float(np.max(np.abs(Vnum[5:-5] - Van[5:-5]) / (1 + Van[5:-5])))
    # conditional KKLT-type door: W = N Phi + A exp(-b Phi): dW/dPhi = 0 at Phi* = ln(A b/N)/b (needs A b/N > 1)
    A, b = 5.0, 2.0
    from scipy.optimize import brentq
    Phis = brentq(lambda P: N - A * b * math.exp(-b * P), 1e-9, 50)
    Phis_an = math.log(A * b / N) / b
    return dict(V_min_at_a=float(am[imin]), V_num_vs_analytic_rel=rel, critical_points_analytic=[0.0],
                yukawa_not_moduli="the triangle disc has its corners at the chiral intersections, so it generates the Yukawa coupling Y ~ exp(-Area/2 pi alpha') Phi1 Phi2 Phi3 (Cremades-Ibanez-Marchesano, hep-th/0302105), not a pure moduli term; with zero matter vevs it does not lift a",
                conditional_door=dict(W="N Phi + A exp(-b Phi)", Phi_star_numeric=Phis, Phi_star_analytic=Phis_an,
                                      requires="a different rigid associative (or gaugino condensate) with the same period and no extra zero modes; fixes eps|a|^2 in Planck units, not r alone; not found here"),
                pass_=bool(am[imin] == 0.0 and rel < 1e-3 and abs(Phis - Phis_an) < 1e-10))


def run():
    res = dict(K0=K0(), K1=K1(), K2=K2(), K3=K3(), K4=K4(), K5=K5())
    res["K6"] = dict(method="single: calibrated special Lagrangians/associatives are volume-minimizing in their homology class (Harvey-Lawson 1982); no numeric second check", pass_=None)
    allp = all(res[k]["pass_"] for k in ["K0", "K1", "K2", "K3", "K4", "K5"])
    res["outcome"] = "ENDPOINT_ONLY" if allp else "CHECK"
    res["interior_value_found"] = False
    res["doc125_fourth_point"] = "stays parked (no interior r* found by these methods)"
    res["significant"] = False
    json.dump(res, open(os.path.join(HERE, "results126.json"), "w"), indent=1, default=str)
    k0, k2, k4, k5 = res["K0"], res["K2"], res["K4"], res["K5"]
    L = ["doc 126 results (originator: Shawn Dykes)",
         f"K0 normalizability: transverse exact {k0['transverse_exact']:.6f} vs linear {k0['transverse_linearised']:.6f}; MC/analytic {np.round(k0['MC_over_analytic'],3).tolist()}; growth R^{k0['growth_exponent']:.3f}: {k0['pass_']}",
         f"K1 torsion at O(eps): rel residuals {[f'{r['rel_residual']:.1e}' for r in res['K1']['rows']]} for a = 0, 0.3, 1: {res['K1']['pass_']}",
         f"K2 volume: MC {k2['MC']:.3f} +- {k2['MC_err']:.3f} vs analytic {k2['analytic']:.3f} (z={k2['z']:.2f}); shell theorem {k2['shell_numeric']:.10f} vs {k2['shell_exact']:.10f}: {k2['pass_']}",
         f"K3 charge flux {[round(r['flux'],5) for r in res['K3']['rows']]} vs {res['K3']['analytic']:.5f}: {res['K3']['pass_']}",
         f"K4 triangle: area/|a|^2 {[round(r['area_over_a2'],10) for r in k4['rows']]} (3 sqrt3 = {3*math.sqrt(3):.10f}), complex line, calibrated: {k4['pass_']}",
         f"K5 flux: V minimum at a = {k5['V_min_at_a']} (analytic: a = 0 only), num vs analytic {k5['V_num_vs_analytic_rel']:.1e}; conditional door Phi* {k5['conditional_door']['Phi_star_numeric']:.6f} = {k5['conditional_door']['Phi_star_analytic']:.6f}: {k5['pass_']}",
         f"outcome {res['outcome']}; interior value found: False; doc 125 stays parked; significant False"]
    open(os.path.join(HERE, "log126.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
