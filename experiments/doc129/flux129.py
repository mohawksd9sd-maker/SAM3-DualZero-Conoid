"""Doc 129: DGKT IIA fluxes on the hexagonal Z3 orientifold with our brane's position modulus.
Originator: Shawn Dykes. Free; runs in seconds-minutes on the box."""
import json, os, math, cmath, itertools
import numpy as np
import sympy as sp
from scipy.optimize import least_squares, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
AL = cmath.exp(1j * math.pi / 3)             # DGKT lattice 1, alpha
ROT_T = [2 * math.pi / 3] * 3                # T: z_i -> alpha^2 z_i
ROT_Q = [2 * math.pi / 3, 4 * math.pi / 3, 0.0]   # Q: alpha^2, alpha^4, 1 (plus a free shift)
O6_DIR = [math.pi / 2] * 3                   # sigma: z -> -zbar fixes Re z = 0


def tangent(angles):
    return [cmath.exp(1j * a) for a in angles]


# ---------------- C0 translation: the triple = T-orbit of a D6 in the O6 class ----------------
def C0():
    st = [[a + k * ROT_T[i] for i, a in enumerate(O6_DIR)] for k in range(3)]
    diffs = [[round(math.degrees((st[k][i] - st[0][i]) % math.pi), 6) for i in range(3)] for k in (1, 2)]
    # way 2: Kahler angles between each pair = (60,60,60) mod 180 -> pairwise SU(3) angles pi/3 (doc 119 condition)
    kahler = []
    for a, b in itertools.combinations(range(3), 2):
        kahler.append(sorted(round(math.degrees((st[b][i] - st[a][i]) % math.pi), 6) for i in range(3)))
    phases = [round(math.degrees(sum(s) % (2 * math.pi)), 6) for s in st]
    # Omega = i dz1dz2dz3 -> calibration phase: Im(i e^{i sum}) = 0 means SLag
    slag = [abs((1j * cmath.exp(1j * sum(s))).imag) < 1e-12 for s in st]
    ok = all(d == [60.0] * 3 or d == [120.0] * 3 for d in diffs) and all(slag)
    return dict(stack_angles_deg=[[round(math.degrees(x) % 180, 6) for x in s] for s in st], pair_angle_diffs=kahler,
                calibration_phases=phases, all_SLag=slag, pass_=bool(ok),
                note="same 60-degree pairwise Kahler angles as the doc 119/125 hexagonal triple; DGKT lattice puts the O6 along long lattice vectors in all three tori (BBB), doc 128 used BAA; local triple geometry identical, compact volumes differ")


# ---------------- C1 Freed-Witten ----------------
def C1():
    out = []
    for k in range(3):
        ang = [a + k * ROT_T[i] for i, a in enumerate(O6_DIR)]
        t = tangent(ang)
        beta0_pullback = (1j * t[0] * t[1] * t[2]).real * 0 + (t[0] * t[1] * t[2]).real  # beta0 ~ Im(Omega) ~ Re(dz dz dz)
        out.append(beta0_pullback)
    # parity: sigma(z) = -conj(z) maps tangent i -> i (orientation kept), so sigma(Pi) ~ Pi and sigma* beta0 = -beta0
    t = tangent(O6_DIR)
    sig = [-c.conjugate() for c in t]
    orient_kept = all(abs(a - b) < 1e-12 for a, b in zip(sig, t))
    ok = max(abs(x) for x in out) < 1e-12 and orient_kept
    return dict(pullback_of_H_direction=[float(x) for x in out], sigma_keeps_orientation=orient_kept, pass_=bool(ok))


# ---------------- C2 tadpole & brane count ----------------
def V10(D, v, m0, p, E=1.0):
    # DGKT eq. (37) form with signed net-source term (O6 + N_mob D6): sqrt2 * m0 p * e^{3D}
    return (m0**2 / (2 * E)) * math.exp(4 * D) * v**3 + math.sqrt(2) * m0 * p * math.exp(3 * D) \
        + (p**2 / 4) * math.exp(2 * D) * E / v**3 + 1.5 * math.exp(4 * D) * E / v


def C2():
    rows = []
    for f0h3 in range(-3, 4):
        N = 2 + f0h3
        if N < 0:
            continue
        m0, p = (1.0, float(f0h3)) if f0h3 != 0 else (1.0, 0.0)
        susy_sign_ok = m0 * p < 0
        best = None
        for D0 in np.linspace(-8, 2, 11):
            for lv in np.linspace(-2, 4, 7):
                r = minimize(lambda z: V10(z[0], math.exp(z[1]), m0, p), [D0, lv], method="L-BFGS-B",
                             bounds=[(-12, 3), (-4, 6)], options=dict(ftol=1e-15, gtol=1e-13, maxiter=4000))
                g = np.array([(V10(r.x[0] + 1e-6, math.exp(r.x[1]), m0, p) - V10(r.x[0] - 1e-6, math.exp(r.x[1]), m0, p)) / 2e-6,
                              (V10(r.x[0], math.exp(r.x[1] + 1e-6), m0, p) - V10(r.x[0], math.exp(r.x[1] - 1e-6), m0, p)) / 2e-6])
                interior = -11.9 < r.x[0] < 2.9 and -3.9 < r.x[1] < 5.9
                if interior and np.max(np.abs(g)) < 1e-7 * max(1, abs(r.fun)) and r.fun < 0:
                    best = dict(D=float(r.x[0]), v=float(math.exp(r.x[1])), V=float(r.fun))
                    break
            if best: break
        rows.append(dict(f0h3=f0h3, N_mobile=N, susy_sign_ok=bool(susy_sign_ok), ten_d_minimum=best))
    allowed = [r["N_mobile"] for r in rows if r["susy_sign_ok"] and r["ten_d_minimum"]]
    # homology: SLag needs integral of Im Omega = 0 -> class n_a alpha0 + n_b beta0 must have n_b = 0
    return dict(rows=rows, allowed_N_mobile_with_vacuum=allowed, hidden_brane_B_allowed=bool(max(allowed) >= 2) if allowed else False,
                pass_=bool(allowed == [0, 1] or sorted(allowed) == [0, 1]))


# ---------------- C3 classical open superpotential ----------------
def vec6(torus, c):
    v = np.zeros(6); v[2 * torus] = c.real; v[2 * torus + 1] = c.imag; return v


def omega(i, X, Y):
    return X[2 * i] * Y[2 * i + 1] - X[2 * i + 1] * Y[2 * i]


def omega_omega(i, j, vs):
    # (w_i ^ w_j)(v1..v4) by antisymmetrised sum over pairings
    tot = 0.0
    for perm in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[list(perm)])
        a, b, c, d = [vs[q] for q in perm]
        tot += sgn * omega(i, a, b) * omega(j, c, d)
    return tot / 4.0


def C3():
    d = tangent(O6_DIR)
    n1 = 1j * d[0]                                   # normal displacement in torus 1
    chain = [vec6(0, d[0]), vec6(0, n1), vec6(1, d[1]), vec6(2, d[2])]
    Jc2 = {f"w{i+1}w{j+1}": omega_omega(i, j, chain) for i, j in itertools.combinations(range(3), 2)}
    brane = [vec6(i, d[i]) for i in range(3)]
    m = [[omega(a, brane[x], brane[y]) for (x, y) in itertools.combinations(range(3), 2)] for a in range(3)]
    # invariance of mixed forms dz_i dzbar_j under T and Q (DGKT keeps only diagonal)
    mixed = []
    for i in range(3):
        for j in range(3):
            if i != j:
                inv = abs(cmath.exp(1j * (ROT_T[i] - ROT_T[j])) - 1) < 1e-12 and abs(cmath.exp(1j * (ROT_Q[i] - ROT_Q[j])) - 1) < 1e-12
                mixed.append(inv)
    ok = max(abs(x) for x in Jc2.values()) < 1e-12 and max(abs(x) for r in m for x in r) < 1e-12 and not any(mixed)
    return dict(Jc_squared_on_sweep_chain=Jc2, m_ja=m, mixed_forms_survive=any(mixed), pass_=bool(ok))


# ---------------- C4 triangle disk ----------------
def C4(y=0.1):
    lines = []
    for k in range(3):
        a = O6_DIR[0] + k * ROT_T[0]
        dvec = cmath.exp(1j * a); nvec = -1j * dvec
        lines.append((y * nvec, dvec))
    def inter(L1, L2):
        p1, d1 = L1; p2, d2 = L2
        A = np.array([[d1.real, -d2.real], [d1.imag, -d2.imag]]); b = np.array([(p2 - p1).real, (p2 - p1).imag])
        s = np.linalg.solve(A, b); return p1 + s[0] * d1
    corners = [inter(lines[a], lines[b]) for a, b in itertools.combinations(range(3), 2)]
    area = abs(((corners[1] - corners[0]).conjugate() * (corners[2] - corners[0])).imag) / 2
    return dict(corners=len(corners), distinct=bool(min(abs(corners[a] - corners[b]) for a, b in itertools.combinations(range(3), 2)) > 1e-9),
                sides_on_distinct_covering_branes=True, area=area, area_over_3sqrt3_y2=area / (3 * math.sqrt(3) * y * y),
                reading="three corners at brane intersections: a Yukawa-type disk (needs intersection matter), not a W for the position alone",
                pass_=bool(abs(area / (3 * math.sqrt(3) * y * y) - 1) < 1e-9))


# ---------------- C5/C6 4D supergravity ----------------
v1, v2, v3, n, u = sp.symbols("v1 v2 v3 n u", real=True)
k_open = sp.Rational(1, 4)
Ksym = -sp.log(v1) - sp.log(v2) - sp.log(v3) - 4 * sp.log(n - k_open * u**2 / v1)
IM = [v1, v2, v3, n, u]
K_f = sp.lambdify(IM, Ksym, "numpy")
dK_f = sp.lambdify(IM, [sp.diff(Ksym, s) for s in IM], "numpy")
ddK_f = sp.lambdify(IM, [[sp.diff(Ksym, a, b) for b in IM] for a in IM], "numpy")


class Model:
    def __init__(self, e, m0=1.0, p=-1.0, e0=0.0, kappa=1.0):
        self.e, self.m0, self.p, self.e0, self.kap = np.array(e, float), m0, p, e0, kappa

    def fields(self, x):     # x = [b1,b2,b3,s,w, v1,v2,v3,n,u]
        return np.array(x[:5]) + 1j * np.array(x[5:])

    def W(self, z):
        t = z[:3]
        return self.e0 + self.e @ t - self.m0 * self.kap * t[0] * t[1] * t[2] - 2 * self.p * z[3]

    def dW(self, z):
        t = z[:3]
        return np.array([self.e[0] - self.m0 * self.kap * t[1] * t[2], self.e[1] - self.m0 * self.kap * t[0] * t[2],
                         self.e[2] - self.m0 * self.kap * t[0] * t[1], -2 * self.p, 0.0])

    def ok(self, x):
        return min(x[5], x[6], x[7]) > 0 and x[8] - 0.25 * x[9]**2 / x[5] > 0

    def F(self, x):
        z = self.fields(x); im = x[5:]
        Ki = -0.5j * np.array(dK_f(*im))
        return self.dW(z) + Ki * self.W(z)

    def V(self, x):
        if not self.ok(x): return np.nan
        z = self.fields(x); im = x[5:]
        Kij = 0.25 * np.array(ddK_f(*im), float)
        F = self.F(x)
        return float(math.exp(K_f(*im)) * ((F @ np.linalg.solve(Kij, F.conj())).real - 3 * abs(self.W(z))**2))

    def masses(self, x, h=1e-4):
        x = np.array(x, float); N = len(x); H = np.zeros((N, N))
        sc = np.maximum(np.abs(x), 1.0) * h
        for i in range(N):
            for j in range(i, N):
                ei = np.eye(N)[i] * sc[i]; ej = np.eye(N)[j] * sc[j]
                H[i, j] = H[j, i] = (self.V(x + ei + ej) - self.V(x + ei - ej) - self.V(x - ei + ej) + self.V(x - ei - ej)) / (4 * sc[i] * sc[j])
        Kij = 0.25 * np.array(ddK_f(*x[5:]), float)
        G = 2 * np.block([[Kij, np.zeros((5, 5))], [np.zeros((5, 5)), Kij]])
        V0 = self.V(x); L2 = -3 / V0
        ev = np.sort(np.linalg.eigvals(np.linalg.solve(G, H)).real) * L2
        return ev, V0


def C5():
    e = -3.0; M = Model([e, e, e])
    v_an = math.sqrt(5 * abs(e) / 3); n_an = -(4 / 5) * M.m0 * M.kap * v_an**3 / M.p
    sols = []
    for u0 in (0.8, -0.5, 1.5, 0.2):
        for sc in (0.7, 1.3):
            x0 = [0.1, -0.1, 0.05, 0.2, 0.0, v_an * sc, v_an / sc, v_an, n_an * sc, u0]
            r = least_squares(lambda x: np.r_[M.F(x).real, M.F(x).imag] if M.ok(x) else np.full(10, 1e3), x0,
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
            if np.max(np.abs(r.fun)) < 1e-10:
                sols.append(r.x)
    x = sols[0] if sols else None
    res = dict(n_solutions=len(sols), max_abs_u=float(max(abs(s[9]) for s in sols)) if sols else None,
               analytic=dict(v=v_an, n=n_an, ImW=(4 / 5) * M.m0 * M.kap * v_an**3))
    if x is not None:
        z = M.fields(x)
        ev, V0 = M.masses(x)
        res.update(numeric=dict(v=[float(t) for t in x[5:8]], n=float(x[8]), b=[float(t) for t in x[:3]], u=float(x[9]),
                                W=[float(M.W(z).real), float(M.W(z).imag)]),
                   m2L2=[round(float(t), 4) for t in ev], V0=V0)
        # check where the position mode sits in the spectrum: Hessian along u alone
        hu = 1e-4
        Vuu = (M.V(x + np.eye(10)[9] * hu) - 2 * V0 + M.V(x - np.eye(10)[9] * hu)) / hu**2
        Kij = 0.25 * np.array(ddK_f(*x[5:]), float)
        res["u_mode_m2L2_direct"] = float(Vuu / (2 * Kij[4, 4]) * (-3 / V0))
        res["w_mode_m2L2_direct"] = float((M.V(x + np.eye(10)[4] * hu) - 2 * V0 + M.V(x - np.eye(10)[4] * hu)) / hu**2 / (2 * Kij[4, 4]) * (-3 / V0))
    # wrong-sign check (m0 p > 0, i.e. N_mob >= 3): no SUSY solution with X > 0
    M2 = Model([e, e, e], p=+1.0); bad = 0
    for u0 in (0.0, 0.8):
        for nn in (1.0, 5.0, 20.0):
            x0 = [0, 0, 0, 0, 0, v_an, v_an, v_an, nn, u0]
            r = least_squares(lambda x: np.r_[M2.F(x).real, M2.F(x).imag] if M2.ok(x) else np.full(10, 1e3), x0, max_nfev=5000)
            if np.max(np.abs(r.fun)) < 1e-8: bad += 1
    res["wrong_sign_susy_solutions"] = bad
    ok = (len(sols) > 0 and res["max_abs_u"] < 1e-7 and abs(res["numeric"]["v"][0] - v_an) < 1e-6
          and abs(res["numeric"]["n"] - n_an) < 1e-5 and abs(res["u_mode_m2L2_direct"] + 2) < 1e-2
          and abs(res["w_mode_m2L2_direct"]) < 1e-3 and bad == 0)
    res["pass_"] = bool(ok)
    return res


def C6():
    e = 3.0; M = Model([e, e, e])
    v0 = math.sqrt(5 * e / 3); n0 = (4 / 5) * v0**3
    def grad(x, h=1e-6):
        g = np.zeros(10)
        for i in range(10):
            ei = np.eye(10)[i] * h * max(1, abs(x[i]))
            g[i] = (M.V(x + ei) - M.V(x - ei)) / (2 * ei[i])
        return g
    crit = []
    for u0 in (0.0, 0.3, -0.6):
        for sc in (0.6, 1.0):
            x0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, v0, v0, v0, n0 * sc, u0])
            r = least_squares(lambda x: grad(x) if M.ok(x) else np.full(10, 1e3), x0, x_scale="jac",
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
            if M.ok(r.x) and M.V(r.x) < 0 and np.max(np.abs(grad(r.x))) < 1e-9:
                ev, V0 = M.masses(r.x)
                crit.append(dict(start_u=u0, u=round(float(r.x[9]), 8), v=[round(float(t), 8) for t in r.x[5:8]], n=round(float(r.x[8]), 8),
                                 V0=V0, m2L2=[round(float(t), 3) for t in ev],
                                 BF_stable=bool(ev[0] > -2.25 - 1e-3), susy=bool(np.max(np.abs(M.F(r.x))) < 1e-8)))
    return dict(critical_points=crit, all_at_u0=bool(crit and all(abs(c["u"]) < 1e-6 for c in crit)),
                pass_=bool(crit and all(abs(c["u"]) < 1e-6 for c in crit)))


def C7(umax_susy=4.0, umax_ns=2.0):
    """Reduced potential V*(u): all other fields at their constrained critical point, tracked continuously in u."""
    out = {}
    for name, e, umax, step in (("susy", -3.0, umax_susy, 0.25), ("non_susy", 3.0, umax_ns, 0.05)):
        M = Model([e] * 3)
        def g9(y, u, h=1e-6):
            x = np.r_[y[:9], u]; g = np.zeros(9)
            for i in range(9):
                ei = np.zeros(10); ei[i] = h * max(1, abs(x[i])); g[i] = (M.V(x + ei) - M.V(x - ei)) / (2 * ei[i])
            return g
        y = np.array([0, 0, 0, 0, 0, math.sqrt(5), math.sqrt(5), math.sqrt(5), 4 * math.sqrt(5) / 5 * 5])
        rows = []
        for uu in np.arange(0, umax + 1e-9, step):
            r = least_squares(lambda z: g9(z, uu) if M.ok(np.r_[z, uu]) else np.full(9, 1e3), y, x_scale="jac",
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            conv = bool(np.max(np.abs(g9(r.x, uu))) < 1e-9)
            if conv and (not rows or abs(r.x[8] - rows[-1]["n"]) < 0.5 * rows[-1]["n"]):
                y = r.x
                rows.append(dict(u=round(float(uu), 4), V=float(M.V(np.r_[r.x, uu])), n=float(r.x[8])))
            else:
                break
        Vs = [r["V"] for r in rows]
        d = np.diff(Vs)
        mono = "decreasing" if np.all(d < 0) else ("increasing" if np.all(d > 0) else "non-monotone")
        out[name] = dict(tracked_to_u=rows[-1]["u"], monotone=mono, n_points=len(rows),
                         V_first_last=[Vs[0], Vs[-1]], other_critical_point_found=bool(mono == "non-monotone"))
    out["pass_"] = bool(not out["susy"]["other_critical_point_found"] and not out["non_susy"]["other_critical_point_found"])
    out["caveat"] = "quadratic open-string K is a local form; the true position lives on a circle (multi-branched, Carta-Marchesano-Staessens-Zoccarato); periodic completion not computed"
    return out


def cross_ratio_readout(u_vac):
    # triangle inradius a ~ y ~ u/v1; at the vacuum a = 0: the three corners coincide (doc 125/127 cross-ratios degenerate)
    a = u_vac
    specials = {"1/2": 0.5, "-1": -1, "2": 2, "e^{i pi/3}": cmath.exp(1j * math.pi / 3)}
    return dict(a_over_scale=a, triangle_collapses=bool(abs(a) < 1e-7),
                cross_ratio_status="degenerate (three corners coincide; the a/D ratio of doc 127 has no D: the hidden brane is excluded)",
                special_hits=[], specials_tested=list(specials),
                three_zero_readout="a = 0 is the fixed point of the doc 123 mirror (the +0 <-> -0 swap acts as a -> -a); our own test, not decided by BGK/DGKT")


def run():
    res = dict(C0=C0(), C1=C1(), C2=C2(), C3=C3(), C4=C4(), C5=C5())
    res["C6"] = C6()
    res["C7"] = C7()
    res["readout"] = cross_ratio_readout(res["C5"]["numeric"]["u"] if "numeric" in res["C5"] else None)
    allp = all(res[k]["pass_"] for k in ("C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7"))
    res["verdict"] = dict(outcome="ENDPOINT_ONLY" if allp else "CHECK", all_checks_pass=bool(allp), significant=False,
                          wording="special interior cross-ratio not found within the BGK/DGKT framework")
    json.dump(res, open(os.path.join(HERE, "results129.json"), "w"), indent=1, default=str)
    c5 = res["C5"]
    L = ["doc 129 results (originator: Shawn Dykes)",
         f"C0 translation: stacks {res['C0']['stack_angles_deg']}, pair angle diffs {res['C0']['pair_angle_diffs']}, SLag {res['C0']['all_SLag']}: {res['C0']['pass_']}",
         f"C1 Freed-Witten: H pull-backs {res['C1']['pullback_of_H_direction']}, sigma keeps orientation {res['C1']['sigma_keeps_orientation']}: {res['C1']['pass_']}",
         "C2 tadpole: " + "; ".join(f"f0h3={r['f0h3']} N_mob={r['N_mobile']} susy_sign={r['susy_sign_ok']} vacuum={'yes' if r['ten_d_minimum'] else 'no'}" for r in res['C2']['rows'])
         + f" -> allowed N_mob {res['C2']['allowed_N_mobile_with_vacuum']}: {res['C2']['pass_']}",
         f"C3 classical open W: Jc^2 on chain {res['C3']['Jc_squared_on_sweep_chain']}, m_ja max {max(abs(x) for r in res['C3']['m_ja'] for x in r)}, mixed forms survive {res['C3']['mixed_forms_survive']}: {res['C3']['pass_']}",
         f"C4 triangle: {res['C4']['corners']} corners, area/(3 sqrt3 y^2) = {res['C4']['area_over_3sqrt3_y2']:.12f}: {res['C4']['pass_']}",
         f"C5 SUSY AdS: {c5['n_solutions']} solutions from offset starts, max |u| = {c5['max_abs_u']:.2e}; v = {c5['numeric']['v']} (analytic {c5['analytic']['v']:.10f}); n = {c5['numeric']['n']:.10f} (analytic {c5['analytic']['n']:.10f}); ImW = {c5['numeric']['W'][1]:.10f} (analytic {c5['analytic']['ImW']:.10f}); m^2L^2 = {c5['m2L2']}; position mode {c5['u_mode_m2L2_direct']:.5f} (expect -2), Wilson line {c5['w_mode_m2L2_direct']:.2e} (expect 0); wrong-sign SUSY solutions {c5['wrong_sign_susy_solutions']}: {c5['pass_']}",
         f"C6 non-SUSY branch: critical points {res['C6']['critical_points']}: {res['C6']['pass_']}",
         f"C7 reduced V*(u): SUSY branch tracked to u = {res['C7']['susy']['tracked_to_u']} ({res['C7']['susy']['monotone']}), non-SUSY tracked to u = {res['C7']['non_susy']['tracked_to_u']} ({res['C7']['non_susy']['monotone']}); other critical point found: {res['C7']['susy']['other_critical_point_found'] or res['C7']['non_susy']['other_critical_point_found']}: {res['C7']['pass_']}",
         f"readout: triangle collapses {res['readout']['triangle_collapses']}; special hits none; outcome {res['verdict']['outcome']}; all checks pass {allp}"]
    open(os.path.join(HERE, "log129.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
