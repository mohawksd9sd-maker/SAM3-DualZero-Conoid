"""Doc 88: stau-Higgs charge/colour-breaking (CCB) vacuum check, computed here at tree level from the SOFTSUSY
DRbar parameters at Q = M_S (fields hu, hd, stau_L, stau_R as real moduli; V = m^2|phi|^2 + F + D terms).
1. EW vacuum: local minimum in the (hu, hd) plane started at (v_u, v_d)/sqrt2 with the tree B*mu fixed by tan beta.
2. Deepest CCB minimum (stau_L, stau_R != 0) from multi-start local minimisation.
3. O(4) bounce action for EW -> CCB along a path optimised over three transverse sine bends (the true bounce has
   S <= our S; straight-path S is an upper bound).  Canonical field = sqrt2 x modulus.
Longevity criterion [C]: S_E > 400 (lifetime > age of the Universe for barrier scale ~ TeV; ln(t_U^4 M^4) ~ 400).
Not included [U]: one-loop effective potential, thermal effects, Delta_tau resummation in y_tau beyond SOFTSUSY's
DRbar y_tau(M_S).  Framework/questions: Shawn Dykes."""
import math, sys
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "doc76"))
from softsusy_2loop import parse_slha   # noqa: E402


def params(txt):
    b = parse_slha(txt)
    ms, hm, g = b["MSOFT"], b["HMIX"], b["GAUGE"]
    tb = hm[(2,)]
    P = dict(mL2=ms[(33,)] ** 2, mE2=ms[(36,)] ** 2, mHu2=ms[(22,)], mHd2=ms[(21,)], mu=hm[(1,)], tb=tb,
             y=b["YE"][(3, 3)], A=b["AE"][(3, 3)], g1=g[(1,)], g2=g[(2,)], v=hm[(3,)])
    P["b"] = (P["mHu2"] + P["mHd2"] + 2 * P["mu"] ** 2) * tb / (1 + tb ** 2)
    return P


def V(x, P):
    hu, hd, l, r = x
    mu = P["mu"]
    v = (P["mHu2"] + mu * mu) * hu * hu + (P["mHd2"] + mu * mu) * hd * hd - 2 * P["b"] * hu * hd
    v += P["mL2"] * l * l + P["mE2"] * r * r + 2 * P["y"] * (P["A"] * hd - mu * hu) * l * r
    v += P["y"] ** 2 * (l * l * r * r + hd * hd * (l * l + r * r))
    v += P["g1"] ** 2 / 8 * (hu * hu - hd * hd - l * l + 2 * r * r) ** 2 + P["g2"] ** 2 / 8 * (hu * hu - hd * hd + l * l) ** 2
    return v


def vacua(P, nstart=40, seed=1):
    f = lambda x: V(x, P)
    sb, cb = P["tb"] / math.sqrt(1 + P["tb"] ** 2), 1 / math.sqrt(1 + P["tb"] ** 2)
    ew = minimize(lambda z: f([z[0], z[1], 0, 0]), [P["v"] * sb / math.sqrt(2), P["v"] * cb / math.sqrt(2)], method="Nelder-Mead",
                  options=dict(xatol=1e-3, fatol=1e-6, maxiter=4000)).x
    ew = np.array([ew[0], ew[1], 0, 0])
    rng = np.random.default_rng(seed)
    S = math.sqrt(max(P["mL2"], P["mE2"])) / max(P["y"], 0.05)
    best = None
    for _ in range(nstart):
        x0 = rng.normal(0, 1, 4) * S * rng.uniform(0.05, 1.0)
        res = minimize(f, x0, method="BFGS", options=dict(gtol=1e-6 * S ** 3, maxiter=3000))
        x = res.x
        if abs(x[2]) > 1e-3 * S and abs(x[3]) > 1e-3 * S and (best is None or res.fun < best[1]):
            best = (x, res.fun)
    return ew, f(ew), best


def bounce_1d(phi, Vs, Vfv):
    """Canonical 1D bounce along a path: phi in [0, L] from false vacuum (0) to true vacuum region (L)."""
    sp = CubicSpline(phi, Vs - Vfv); dsp = sp.derivative()
    L = phi[-1]

    def shoot(p0, want=False):
        def rhs(rho, y):
            return [y[1], dsp(min(max(y[0], 0), L)) - 3 * y[1] / max(rho, 1e-12)]
        ev_over = lambda rho, y: y[0]; ev_over.terminal = True; ev_over.direction = -1
        ev_turn = lambda rho, y: y[1]; ev_turn.terminal = True; ev_turn.direction = 1
        R = 50.0 * L / math.sqrt(max(abs(sp(p0)), 1e-30)) + 1.0
        s = solve_ivp(rhs, [1e-9 * R, R], [p0, 0.0], events=[ev_over, ev_turn], rtol=1e-8, atol=1e-10 * L, dense_output=want, max_step=R / 200)
        over = len(s.t_events[0]) > 0
        return over, s

    # true-vacuum side: find p where V(p) < 0 (below false vacuum)
    neg = np.where(Vs - Vfv < 0)[0]
    neg = neg[neg > 2]
    if len(neg) == 0:
        return float("inf")
    lo, hi = phi[neg[0]], L          # undershoot at lo (starts barely below barrier), overshoot near L
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        over, _ = shoot(mid)
        if over:
            hi = mid
        else:
            lo = mid
    _, s = shoot(hi, want=True)
    rho, y = s.t, s.y
    integrand = rho ** 3 * y[1] ** 2
    return 0.5 * math.pi ** 2 * float(np.trapezoid(integrand, rho))     # virial: S = (pi^2/2) int rho^3 phi'^2


def path_action(c, fv, tv, E, P, n=300):
    s = np.linspace(0, 1, n)
    pts = fv[None, :] + s[:, None] * (tv - fv)[None, :] + np.sin(np.pi * s)[:, None] * (c[None, :] @ E)
    d = np.sqrt(((np.diff(pts, axis=0)) ** 2).sum(1)) * math.sqrt(2)       # canonical length
    phi = np.concatenate([[0], np.cumsum(d)])
    Vs = np.array([V(p, P) for p in pts])
    return bounce_1d(phi, Vs, Vs[0])


def ccb(txt, optimise=True):
    P = params(txt)
    ew, Vew, best = vacua(P)
    out = dict(V_ew=Vew, ccb_found=best is not None)
    if best is None or best[1] >= Vew:
        out.update(deeper=False, S=None)
        return out
    tv = best[0]
    out.update(deeper=True, V_ccb=best[1], ccb_point=list(map(float, tv)))
    u = (tv - ew) / np.linalg.norm(tv - ew)
    Q, _ = np.linalg.qr(np.column_stack([u, np.eye(4)]))
    E = Q[:, 1:4].T * np.linalg.norm(tv - ew)
    S0 = path_action(np.zeros(3), ew, tv, E, P)
    out["S_straight"] = S0
    if optimise and np.isfinite(S0) and S0 < 4000:
        r = minimize(lambda c: path_action(c, ew, tv, E, P), np.zeros(3), method="Nelder-Mead",
                     options=dict(maxfev=60, xatol=1e-3, fatol=0.5))
        out["S"] = min(S0, float(r.fun)); out["bend"] = list(map(float, r.x))
    else:
        out["S"] = S0
    # Kitahara-Yoshinaga fit (arXiv:1303.0461) [R, comparison only]: max |mu tan b| in GeV
    mL, mE = math.sqrt(P["mL2"]), math.sqrt(P["mE2"])
    out["KY_mutanb_max"] = 56.9 * math.sqrt(mL * mE) + 57.1 * (mL + 1.03 * mE) - 1.28e4 + 1.67e6 / (mL + mE) - 6.41e6 * (1 / mL + 0.983 / mE)
    out["mutanb"] = abs(P["mu"] * P["tb"])
    return out


if __name__ == "__main__":
    import json, time
    t = time.time()
    print(json.dumps(ccb(open(sys.argv[1]).read()), default=float), time.time() - t)
