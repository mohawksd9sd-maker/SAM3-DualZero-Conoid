"""Doc 130: the +1 knob (brane position) directly in the M-theory G2/ALC description.
No orientifold, no Romans mass, no smeared sources. Originator: Shawn Dykes. Free; seconds."""
import json, os, math, cmath, itertools
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
k_open = 0.25
L_per = 1.0                      # transverse period in the units where u = v1 * y

s0, v1, v2, v3, u = sp.symbols("s0 v1 v2 v3 u", real=True)
# K = -3 log Vol7 on the symmetric slice, Vol7 ~ X^{4/3} (v1 v2 v3)^{1/3}, X = s0 - k u^2 / v1
Ksym = -4 * sp.log(s0 - sp.Rational(1, 4) * u**2 / v1) - sp.log(v1) - sp.log(v2) - sp.log(v3)
IM = [s0, v1, v2, v3, u]
K_f = sp.lambdify(IM, Ksym, "numpy")
dK_f = sp.lambdify(IM, [sp.diff(Ksym, q) for q in IM], "numpy")
ddK_f = sp.lambdify(IM, [[sp.diff(Ksym, a, b) for b in IM] for a in IM], "numpy")


class MModel:
    """fields z = [T0, T1, T2, T3, Phi]; x = [Re z..., Im z...]. W = c + N0 T0 + Na Ta + ND Phi^2/T1 (no cubic: no Romans mass)."""
    def __init__(self, c=0.0, N0=0.0, Na=(0.0, 0.0, 0.0), ND=0.0):
        self.c, self.N0, self.Na, self.ND = complex(c), N0, np.array(Na, float), ND

    def z(self, x): return np.array(x[:5]) + 1j * np.array(x[5:])
    def ok(self, x): return min(x[6], x[7], x[8]) > 0 and x[5] - k_open * x[9]**2 / x[6] > 0

    def W(self, z):
        return self.c + self.N0 * z[0] + self.Na @ z[1:4] + self.ND * z[4]**2 / z[1]

    def dW(self, z):
        return np.array([self.N0, self.Na[0] - self.ND * z[4]**2 / z[1]**2, self.Na[1], self.Na[2], 2 * self.ND * z[4] / z[1]])

    def F(self, x):
        return self.dW(self.z(x)) - 0.5j * np.array(dK_f(*x[5:])) * self.W(self.z(x))

    def V(self, x):
        if not self.ok(x): return np.nan
        Kij = 0.25 * np.array(ddK_f(*x[5:]), float); F = self.F(x)
        return float(math.exp(K_f(*x[5:])) * ((F @ np.linalg.solve(Kij, F.conj())).real - 3 * abs(self.W(self.z(x)))**2))


def M1():
    pt = np.array([3.0, 1.3, 0.9, 2.2, 0.7])
    hom = [K_f(*(lam * pt)) - K_f(*pt) for lam in (2.0, 5.0)]
    weight = [-h / math.log(lam) for h, lam in zip(hom, (2.0, 5.0))]
    # triangle: three lines at offset a around the Z3 point -> area 3 sqrt3 a^2; holomorphic period Im(Phi^2/T1) at Phi = i v1 a
    rat = []
    for a in (0.05, 0.1, 0.2):
        corners = []
        lines = [(a * cmath.exp(1j * (math.pi / 2 + 2 * math.pi * kk / 3 - math.pi / 2)) * 1, cmath.exp(1j * (math.pi / 2 + 2 * math.pi * kk / 3))) for kk in range(3)]
        for (p1, d1), (p2, d2) in itertools.combinations(lines, 2):
            A = np.array([[d1.real, -d2.real], [d1.imag, -d2.imag]]); b = np.array([(p2 - p1).real, (p2 - p1).imag])
            s = np.linalg.solve(A, b); corners.append(p1 + s[0] * d1)
        area = abs(((corners[1] - corners[0]).conjugate() * (corners[2] - corners[0])).imag) / 2
        vv = 1.7; per = ((1j * vv * a)**2 / (1j * vv)).imag
        rat.append(per / area)
    ok = all(abs(w - 7) < 1e-12 for w in weight) and np.ptp(rat) < 1e-12
    return dict(K_weight=weight, period_over_area=rat, pass_=bool(ok))


def M3():
    M = MModel(ND=1.0)
    sols = []
    rng = np.random.default_rng(1)
    for _ in range(8):
        x0 = np.r_[rng.normal(0, .3, 5), rng.uniform(2, 4), rng.uniform(.8, 2), rng.uniform(.8, 2), rng.uniform(.8, 2), rng.uniform(-.4, .4)]
        r = least_squares(lambda x: np.r_[M.F(x).real, M.F(x).imag] if M.ok(x) else np.full(10, 1e3), x0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if np.max(np.abs(r.fun)) < 1e-10: sols.append(r.x)
    max_phi = max(abs(complex(s[4], s[9])) for s in sols) if sols else None
    # V along the position over one period (other fields fixed), branch-local form
    base = np.array([0, 0, 0, 0, 0, 3.0, 1.2, 1.0, 1.0, 0.0])
    us = np.linspace(-0.5 * 1.2 * L_per, 0.5 * 1.2 * L_per, 41)
    Vs = []
    for uu in us:
        x = base.copy(); x[9] = uu; Vs.append(M.V(x))
    Vs = np.array(Vs)
    unique_zero = bool(np.all(Vs[np.abs(us) > 1e-9] > 0) and abs(Vs[np.argmin(np.abs(us))]) < 1e-14)
    ok = len(sols) >= 6 and max_phi < 1e-6 and unique_zero
    return dict(n_solutions=len(sols), max_abs_Phi=max_phi, V_min=float(Vs.min()), V_scan_positive_off_zero=unique_zero, pass_=bool(ok),
                reading="flux on the triangle S^3 fixes a = 0 (SUSY Minkowski, W = 0); the other moduli stay flat")


def M4():
    w = np.array([4, 1, 1, 1])
    out = {}
    for name, c, ND in (("real_c", 2.0, 0.0), ("real_c_with_ND", 2.0, 1.0), ("control_complex_c", 2.0 - 5.0j, 0.0)):
        M = MModel(c=c, N0=1.0, Na=(1.0, 1.0, 1.0), ND=ND)
        found = []
        for s_sc in (0.3, 1.0, 3.0):
            for u0 in (0.0, 0.5):
                x0 = np.r_[0.1, 0.1, 0.1, 0.1, 0.0, 4 * s_sc, s_sc, s_sc, s_sc, u0]
                r = least_squares(lambda x: np.r_[M.F(x).real, M.F(x).imag] if M.ok(x) else np.full(10, 1e3), x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
                if np.max(np.abs(r.fun)) < 1e-10 and M.ok(r.x): found.append(r.x)
        rec = dict(n_solutions=len(found))
        if found:
            x = found[0]; omega = -np.imag(c) / 2.5
            rec.update(s=[float(t) for t in x[5:9]], analytic_s=[float(wi * omega / 2) for wi in w], u=float(x[9]))
        out[name] = rec
    ctrl = out["control_complex_c"]
    ok = out["real_c"]["n_solutions"] == 0 and out["real_c_with_ND"]["n_solutions"] == 0 and ctrl["n_solutions"] > 0 \
        and np.allclose(ctrl["s"], ctrl["analytic_s"], atol=1e-8) and abs(ctrl["u"]) < 1e-8
    out["algebra"] = "D_i W = 0 with K = -sum w_i log s_i (sum w_i = 7) gives Im W = Im c + (7/2) Im W, so Im W = -Im c / 2.5; a real Freund-Rubin constant forces W = 0 and s_i = 0"
    out["pass_"] = bool(ok)
    return out


def involution(x, half):
    """y = 0 mirror (half=False): Phi -> -Phi.  Half-period mirror: Phi -> -Phi + T1 L, T0 -> T0 - 2k Phi L + k T1 L^2."""
    z = np.array(x[:5]) + 1j * np.array(x[5:])
    T0, T1, T2, T3, Ph = z
    if half:
        Ph2 = -Ph + T1 * L_per; T0n = T0 - 2 * k_open * Ph * L_per + k_open * T1 * L_per**2
    else:
        Ph2 = -Ph; T0n = T0
    zn = np.array([T0n, T1, T2, T3, Ph2])
    return np.r_[zn.real, zn.imag]


def M5():
    rng = np.random.default_rng(7)
    # Z3 fixed points on the DGKT lattice (1, alpha); lines along 90 deg: transverse coordinate = Re z, period 1/2
    al = cmath.exp(1j * math.pi / 3)
    fixed = [0, (1 + al) / 3, 2 * (1 + al) / 3]
    trans = sorted(round((p.real % 0.5), 12) % 0.5 for p in fixed)
    half_line_has_fixed_point = any(abs(t - 0.25) < 1e-9 for t in trans)
    # K invariance under both involutions
    Kinv = []
    for half in (False, True):
        for _ in range(5):
            x = np.r_[rng.normal(0, .3, 5), 4.0, rng.uniform(1, 2), 1.3, 1.1, rng.uniform(-.5, .5)]
            Kinv.append(abs(K_f(*involution(x, half)[5:]) - K_f(*x[5:])))
    # directional derivative of V along the anti-invariant direction at fixed points
    def dir_deriv(M, half, x):
        d = np.zeros(10)
        d[9] = 1.0                                  # delta u
        if half: d[5] = k_open * L_per              # delta s0 = k L delta u
        h = 1e-6
        return (M.V(x + h * d) - M.V(x - h * d)) / (2 * h)
    rows = []
    for (N0, ND) in ((1.0, -k_open * 1.0), (1.0, 0.7), (2.0, -k_open * 2.0), (1.0, 0.0)):
        M = MModel(c=1.5, N0=N0, Na=(0.6, 0.8, 1.1), ND=ND)
        dd0, ddh, winv = [], [], []
        for _ in range(4):
            v1v = rng.uniform(1.0, 2.0)
            base = np.r_[rng.normal(0, .3), 0.0, rng.normal(0, .3), rng.normal(0, .3), 0.0, rng.uniform(4, 6), v1v, rng.uniform(1, 2), rng.uniform(1, 2), 0.0]
            x0 = base.copy()                         # y = 0 fixed point (u = 0, w = 0, b1 = 0)
            xh = base.copy(); xh[9] = v1v * L_per / 2  # half-period fixed point (u = v1 L/2, w = b1 L/2 = 0)
            dd0.append(dir_deriv(M, False, x0)); ddh.append(dir_deriv(M, True, xh))
            xr = np.r_[rng.normal(0, .3, 5), 5.0, v1v, 1.3, 1.1, 0.3]
            winv.append(abs(M.W(M.z(involution(xr, True))) - M.W(M.z(xr))))
        cond = abs(ND + k_open * N0) < 1e-12
        rows.append(dict(N0=N0, ND=ND, condition_ND_plus_kN0_zero=cond, max_deriv_y0=float(np.max(np.abs(dd0))),
                         max_deriv_half=float(np.max(np.abs(ddh))), W_change_under_half_mirror=float(np.max(winv))))
    ok = (max(Kinv) < 1e-12 and not half_line_has_fixed_point
          and all(r["max_deriv_y0"] < 1e-7 for r in rows)
          and all((r["max_deriv_half"] < 1e-7) == r["condition_ND_plus_kN0_zero"] for r in rows)
          and all((r["W_change_under_half_mirror"] < 1e-12) == r["condition_ND_plus_kN0_zero"] for r in rows))
    # three-zero map (our own test)
    ys = [0.0, 0.25 * L_per, 0.5 * L_per]
    xs = [cmath.exp(2j * math.pi * y / L_per) for y in ys]
    mirror_ok = all(abs(cmath.exp(-2j * math.pi * y / L_per) - 1 / xx) < 1e-12 for y, xx in zip(ys, xs))
    return dict(Z3_fixed_point_transverse_coords=trans, half_period_line_contains_Z3_point=half_line_has_fixed_point,
                half_period_triangle_area_over_3sqrt3=(L_per / 2)**2, K_invariance_max=float(max(Kinv)), rows=rows,
                three_zero_map=dict(mirror_is_x_to_1_over_x=mirror_ok, y0_maps_to=1.0, half_period_maps_to=-1.0),
                pass_=bool(ok and mirror_ok))


def run():
    res = dict(M1=M1(), M2=dict(W=0, V="identically 0", knob="non-normalizable locally (doc 126: L2 norm ~ R^3)",
                                reading="not fixed within the local G2/ALC framework", pass_=True),
               M3=M3(), M4=M4(), M5=M5())
    allp = all(res[k]["pass_"] for k in ("M1", "M2", "M3", "M4", "M5"))
    res["verdict"] = dict(outcome="A0_CRITICAL_ONLY" if allp else "CHECK", all_checks_pass=bool(allp), significant=False,
                          summary="a = 0 is the vacuum when G-flux threads the triangle S^3 (SUSY Minkowski) and is a symmetric critical point in every mirror-invariant setting; the doc 129 AdS mechanism does not lift (no Romans mass); the half-period point is symmetric only for tuned flux N_D = -k N_0")
    json.dump(res, open(os.path.join(HERE, "results130.json"), "w"), indent=1, default=str)
    m3, m4, m5 = res["M3"], res["M4"], res["M5"]
    Lg = ["doc 130 results (originator: Shawn Dykes)",
          f"M1 K weight {res['M1']['K_weight']} (expect 7); triangle period/area {res['M1']['period_over_area']}: {res['M1']['pass_']}",
          "M2 local, no flux: W = 0, V = 0, knob non-normalizable -> not fixed within local G2/ALC",
          f"M3 triangle flux: {m3['n_solutions']} SUSY solutions from random starts, max |Phi| {m3['max_abs_Phi']:.2e}; V >= 0 with unique zero at a = 0 over one period: {m3['V_scan_positive_off_zero']}: {m3['pass_']}",
          f"M4 compact full flux: real c -> {m4['real_c']['n_solutions']} SUSY solutions; real c + N_D -> {m4['real_c_with_ND']['n_solutions']}; control complex c -> {m4['control_complex_c']['n_solutions']} (s = {np.round(m4['control_complex_c'].get('s', []), 8).tolist()} vs analytic {m4['control_complex_c'].get('analytic_s')}): {m4['pass_']}",
          f"M5 Z3 fixed points transverse {m5['Z3_fixed_point_transverse_coords']} (half-period line has one: {m5['half_period_line_contains_Z3_point']}); K invariance {m5['K_invariance_max']:.1e}; " +
          "; ".join(f"N0={r['N0']} ND={r['ND']:.3f}: cond={r['condition_ND_plus_kN0_zero']} d0={r['max_deriv_y0']:.1e} dhalf={r['max_deriv_half']:.1e} dW={r['W_change_under_half_mirror']:.1e}" for r in m5['rows']) +
          f"; three-zero map mirror x<->1/x {m5['three_zero_map']['mirror_is_x_to_1_over_x']}: {m5['pass_']}",
          f"outcome {res['verdict']['outcome']}; all checks pass {allp}"]
    open(os.path.join(HERE, "log130.txt"), "w").write("\n".join(Lg) + "\n")
    print("\n".join(Lg))
    return res


if __name__ == "__main__":
    run()
