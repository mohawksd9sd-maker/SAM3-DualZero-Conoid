"""Doc 158 supergravity / superpotential parts (M3, M4). Originator: Shawn Dykes."""
import math, cmath, itertools
import numpy as np
from scipy.optimize import least_squares

L = 1.0
MIMG = 12


# ---------------- M3: three brane moduli ----------------
def K3(im):
    s0, v1, v2, v3, u1, u2, u3 = im
    X = s0 - 0.25 * (u1 * u1 / v1 + u2 * u2 / v2 + u3 * u3 / v3)
    return -4 * math.log(X) - math.log(v1) - math.log(v2) - math.log(v3)


def dK3(im):
    s0, v1, v2, v3, u1, u2, u3 = im
    X = s0 - 0.25 * (u1 * u1 / v1 + u2 * u2 / v2 + u3 * u3 / v3)
    v = (v1, v2, v3); u = (u1, u2, u3)
    g = np.zeros(7); g[0] = -4 / X
    for i in range(3):
        g[1 + i] = -4 / X * (0.25 * u[i]**2 / v[i]**2) - 1 / v[i]
        g[4 + i] = -4 / X * (-0.5 * u[i] / v[i])
    return g


class M3Model:
    """z = [T0, T1, T2, T3, Phi1, Phi2, Phi3]; W = c + N0 T0 + Na.T + sum ND_i Phi_i^2/T_i + A/(T1 T2 T3)."""
    def __init__(self, c, N0, Na, ND, A=0.0):
        self.c, self.N0, self.Na, self.ND, self.A = complex(c), N0, np.array(Na, float), np.array(ND, float), A
    def z(self, x): return x[:7] + 1j * x[7:]
    def ok(self, x):
        s0, v1, v2, v3, u1, u2, u3 = x[7:]
        return min(v1, v2, v3) > 0.02 and s0 - 0.25 * (u1**2 / v1 + u2**2 / v2 + u3**2 / v3) > 0.02
    def W(self, z):
        T = z[1:4]; P = z[4:7]
        return self.c + self.N0 * z[0] + self.Na @ T + np.sum(self.ND * P**2 / T) + self.A / np.prod(T)
    def dW(self, z):
        T = z[1:4]; P = z[4:7]; pr = np.prod(T)
        d = np.zeros(7, complex); d[0] = self.N0
        d[1:4] = self.Na - self.ND * P**2 / T**2 - self.A / (pr * T)
        d[4:7] = 2 * self.ND * P / T
        return d
    def F(self, x):
        z = self.z(x); return self.dW(z) - 0.5j * dK3(x[7:]) * self.W(z)
    def res(self, x):
        if not self.ok(x): return np.full(14, 1e3)
        f = self.F(x); return np.r_[f.real, f.imag]


def jac(fun, x, h=1e-7):
    f0 = fun(x); Jm = np.zeros((len(f0), len(x)))
    for i in range(len(x)):
        e = np.zeros(len(x)); e[i] = h; Jm[:, i] = (fun(x + e) - fun(x - e)) / (2 * h)
    return Jm


def solve_many(model, n, rng, x0f):
    sols = []
    for _ in range(n):
        r = least_squares(model.res, x0f(rng), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
        if model.ok(r.x) and np.max(np.abs(r.fun)) < 1e-10: sols.append(r.x)
    return sols


def M3(rng):
    names = ["ReT0", "ReT1", "ReT2", "ReT3", "RePhi1", "RePhi2", "RePhi3", "ImT0", "ImT1", "ImT2", "ImT3", "ImPhi1", "ImPhi2", "ImPhi3"]
    def x0f(r): return np.r_[r.normal(0, .3, 4), r.normal(0, .2, 3), r.uniform(2, 6), r.uniform(.5, 2, 3), r.normal(0, .2, 3)]
    out = {}
    for case, ND in (("a_only_ND3", (0.0, 0.0, 0.5)), ("b_all_ND", (0.5, 0.4, 0.6)), ("control_no_ND", (0.0, 0.0, 0.0))):
        M = M3Model(1.5 - 5j, 1.0, (0.6, 0.8, 1.1), ND)
        sols = solve_many(M, 12, rng, x0f)
        rec = dict(n_solutions=len(sols))
        if sols:
            nulls = []; maxphi = 0.0; phi_axion_null = []
            for s in sols:
                Jm = jac(M.res, s); sv = np.linalg.svd(Jm)[1]; null = int((sv < 1e-6 * sv[0]).sum())
                Vn = np.linalg.svd(Jm)[2][len(sv) - null:] if null else np.zeros((0, 14))
                nulls.append(null); maxphi = max(maxphi, float(np.max(np.abs(s[[4, 5, 6, 11, 12, 13]]))))
                # which Re Phi_i are (in) null directions: projection weight of e_i onto the null space
                phi_axion_null.append([round(float(np.linalg.norm(Vn[:, 4 + i])), 6) for i in range(3)])
            rec.update(null_dims=sorted(set(nulls)), max_abs_Phi_components=maxphi, RePhi_null_weight=phi_axion_null[0],
                       ImPhi_at_solutions=float(np.max(np.abs(np.array(sols)[:, 11:14]))))
        out[case] = rec
    # analytic way 2: F_Phi_i = 2 ND_i Phi_i / T_i + K_Phi_i W, K_Phi_i = -(i/2) dK/du_i proportional to u_i: Phi = 0 solves; at Phi = 0 the
    # Re Phi_i direction enters F only through 2 ND_i dPhi/T_i -> null iff ND_i = 0
    # (c) runaway: doc 133 W_eff = A/(T1 T2 T3); with and without the untwisted flux
    rc = {}
    for nm, (c, N0, Na) in (("A_only (doc 133)", (0.0, 0.0, (0, 0, 0))), ("A_plus_untwisted_flux", (1.5 - 5j, 1.0, (0.6, 0.8, 1.1)))):
        M = M3Model(c, N0, Na, (0.0, 0.0, 0.0), A=0.7)
        sols = solve_many(M, 12, rng, x0f)
        rc[nm] = dict(n_solutions=len(sols), volumes=[np.round(s[8:11], 4).tolist() for s in sols[:3]])
    out["c_runaway"] = rc
    return out


# ---------------- M4: matter vevs ----------------
def charges_kernel():
    Qc = np.array([[1, -1, 0], [0, 1, -1], [-1, 0, 1]])  # rows: Q1, Q2, Q3; columns: U(1)_a charges
    inv = [n for n in itertools.product(range(10), repeat=3) if sum(n) <= 9 and sum(n) > 0 and not np.any(np.array(n) @ Qc)]
    only_M = all(n[0] == n[1] == n[2] for n in inv)
    # way 1: integer kernel of Qc^T: rank 2 -> 1-dim kernel spanned by (1,1,1)
    rk = int(np.linalg.matrix_rank(Qc))
    return dict(invariant_monomials_deg_le_9=inv, only_powers_of_M=bool(only_M), charge_rank=rk, kernel_dim=3 - rk)


def Ysum(P, T, m=MIMG):
    return sum(np.exp(1j * (P + k * T * L)**2 / T) for k in range(-m, m + 1))


def dYsum(P, T, m=MIMG):
    return sum(2j * (P + k * T * L) / T * np.exp(1j * (P + k * T * L)**2 / T) for k in range(-m, m + 1))


def Ysingle(P, T): return np.exp(1j * P * P / T)
def dYsingle(P, T): return 2j * P / T * np.exp(1j * P * P / T)


def global_F(vars_, T, ND, G, dGP, dGM):
    P = complex(vars_[0], vars_[1]); q = [complex(vars_[2 + 2 * i], vars_[3 + 2 * i]) for i in range(3)]
    M = q[0] * q[1] * q[2]
    FP = 2 * ND * P / T + dGP(P, M)
    FQ = [dGM(P, M) * M / qi if abs(qi) > 1e-300 else dGM(P, M) * q[(i + 1) % 3] * q[(i + 2) % 3] for i, qi in enumerate(q)]
    FQ = [dGM(P, M) * q[(i + 1) % 3] * q[(i + 2) % 3] for i in range(3)]
    f = np.array([FP] + FQ); return np.r_[f.real, f.imag]


def M4(rng):
    T = 0.3 + 2.0j; ND = 1.0; out = dict(kernel=charges_kernel())
    # (b) theorem numerics: G = g(X), X = e^{i P^2/T} M, random polynomial g
    maxP = 0.0; nsol = 0; euler = 0.0
    for trial in range(8):
        deg = 1 + trial % 4; co = rng.normal(size=deg) + 1j * rng.normal(size=deg)
        g1 = lambda X: sum((k + 1) * co[k] * X**k for k in range(deg))                   # g'(X)
        dGP = lambda P, M: g1(Ysingle(P, T) * M) * dYsingle(P, T) * M
        dGM = lambda P, M: g1(Ysingle(P, T) * M) * Ysingle(P, T)
        for _ in range(6):
            r = least_squares(lambda v: global_F(v, T, ND, None, dGP, dGM), rng.normal(0, 1, 8), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
            if np.max(np.abs(r.fun)) < 1e-10:
                nsol += 1; P = complex(r.x[0], r.x[1]); maxP = max(maxP, abs(P))
                q = [complex(r.x[2 + 2 * i], r.x[3 + 2 * i]) for i in range(3)]; M = q[0] * q[1] * q[2]
                euler = max(euler, abs(3 * M * dGM(P, M)))
    out["b_theorem"] = dict(n_solutions=nsol, max_abs_Phi=maxP, max_euler_sum=euler)
    # (c) image sum: zeros of Y and SUSY points
    Pstar = math.pi / (2 * L) + T * L / 2
    zroot = least_squares(lambda v: [Ysum(complex(*v), T).real, Ysum(complex(*v), T).imag], [Pstar.real + 0.2, Pstar.imag - 0.2], xtol=1e-15, ftol=1e-15).x
    zroot = complex(*zroot)
    dGP = lambda P, M: dYsum(P, T) * M; dGM = lambda P, M: Ysum(P, T)
    sols = []
    for _ in range(40):
        v0 = np.r_[rng.uniform(-1, 3), rng.uniform(-0.5, 2.5), rng.normal(0, 1.5, 6)]
        r = least_squares(lambda v: global_F(v, T, ND, None, dGP, dGM), v0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
        if np.max(np.abs(r.fun)) < 1e-10:
            P = complex(r.x[0], r.x[1]); q = [complex(r.x[2 + 2 * i], r.x[3 + 2 * i]) for i in range(3)]
            sols.append((P, q[0] * q[1] * q[2]))
    nz = [(P, M) for P, M in sols if abs(M) > 1e-6]
    pos = sorted(set(round((P.imag / T.imag / L) % 1.0, 6) for P, M in nz))
    Mpred = -2 * ND * zroot / (T * dYsum(zroot, T))
    Mmatch = min((abs(M - (-2 * ND * P / (T * dYsum(P, T)))) for P, M in nz), default=None)
    zero_Phi = sum(1 for P, M in sols if abs(P) < 1e-6 and abs(M) < 1e-6)
    out["c_image_sum"] = dict(T=[T.real, T.imag], theta_zero_predicted=[Pstar.real, Pstar.imag], theta_zero_numeric=[zroot.real, zroot.imag],
                              zero_match=abs(zroot - Pstar), Y_at_zero=abs(Ysum(Pstar, T)), n_solutions=len(sols), n_Phi0_M0=zero_Phi,
                              n_with_matter_vev=len(nz), position_y_over_L_of_matter_vacua=pos, M_formula_max_err=Mmatch,
                              M_at_predicted_zero=[Mpred.real, Mpred.imag], x_at_matter_vacua=[complex(cmath.exp(2j * math.pi * y)).real for y in pos])
    # C4 controls: single image (no zeros) -> Phi = 0 only; Phi-dependent prefactor -> nonzero Phi appears
    def run_ctrl(dGP, dGM, n=30):
        res = []
        for _ in range(n):
            r = least_squares(lambda v: global_F(v, T, ND, None, dGP, dGM), rng.normal(0, 1.5, 8), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
            if np.max(np.abs(r.fun)) < 1e-10:
                q = [complex(r.x[2 + 2 * i], r.x[3 + 2 * i]) for i in range(3)]; res.append((complex(r.x[0], r.x[1]), q[0] * q[1] * q[2]))
        return res
    s1 = run_ctrl(lambda P, M: dYsingle(P, T) * M, lambda P, M: Ysingle(P, T))
    b = 0.8
    s2 = run_ctrl(lambda P, M: (b * Ysingle(P, T) + (1 + b * P) * dYsingle(P, T)) * M, lambda P, M: (1 + b * P) * Ysingle(P, T))
    out["C4"] = dict(single_image_n=len(s1), single_image_max_Phi=max((abs(P) for P, M in s1), default=None),
                     prefactor_n=len(s2), prefactor_nonzero_Phi=sorted(set(round(abs(P), 6) for P, M in s2 if abs(P) > 1e-6)), prefactor_expected=1 / b)
    return out


# ---------------- M4(d): supergravity, doc 131 J4 model ----------------
class J4Model:
    """z = [T0, T1, T2, T3, Phi, q]; K = -4 log(s0 - u^2/(4 v1)) - sum log v + |q|^2; W = extra + ND Phi^2/T1 + Y(Phi, T1) q^3."""
    def __init__(self, ND=1.0, image_sum=True, c=0.0, N0=0.0, Na=(0, 0, 0)):
        self.ND, self.img, self.c, self.N0, self.Na = ND, image_sum, complex(c), N0, np.array(Na, float)
    def Y(self, P, T): return Ysum(P, T) if self.img else Ysingle(P, T)
    def W(self, z):
        return self.c + self.N0 * z[0] + self.Na @ z[1:4] + self.ND * z[4]**2 / z[1] + self.Y(z[4], z[1]) * z[5]**3
    def ok(self, x):
        s0, v1, v2, v3, u = x[6:11]
        return min(v1, v2, v3) > 0.05 and s0 - 0.25 * u * u / v1 > 0.05
    def F(self, x):
        z = x[:6] + 1j * x[6:]; h = 1e-7; out = []
        s0, v1, v2, v3, u = x[6:11]; X = s0 - 0.25 * u * u / v1
        dKim = np.array([-4 / X, -4 / X * 0.25 * u * u / v1**2 - 1 / v1, -1 / v2, -1 / v3, -4 / X * (-0.5 * u / v1)])
        Wz = self.W(z)
        for i in range(6):
            d = np.zeros(6, complex); d[i] = h
            dW = (self.W(z + d) - self.W(z - d)) / (2 * h)
            Ki = -0.5j * dKim[i] if i < 5 else np.conj(z[5])
            out.append(dW + Ki * Wz)
        return np.array(out)
    def res(self, x):
        if not self.ok(x): return np.full(12, 1e3)
        try:
            f = self.F(x)
        except (OverflowError, ValueError, FloatingPointError):
            return np.full(12, 1e3)
        if not np.all(np.isfinite(f)): return np.full(12, 1e3)
        return np.r_[f.real, f.imag]


def M4d(rng):
    out = {}
    for nm, kw in (("single_image (doc 131 J4)", dict(image_sum=False)), ("image_sum", dict(image_sum=True)),
                   ("image_sum + untwisted flux, complex c", dict(image_sum=True, c=1.5 - 5j, N0=1.0, Na=(0.6, 0.8, 1.1)))):
        M = J4Model(**kw); sols = []
        for _ in range(16):
            x0 = np.r_[rng.normal(0, .3, 4), rng.uniform(-1, 2.5), rng.normal(0, .6), rng.uniform(2, 6), rng.uniform(1, 2.5), rng.uniform(.8, 2), rng.uniform(.8, 2), rng.uniform(-.5, 2.0), rng.normal(0, .6)]
            r = least_squares(M.res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            if M.ok(r.x) and np.max(np.abs(r.fun)) < 1e-9: sols.append(r.x)
        rec = dict(n_solutions=len(sols))
        if sols:
            ys = [float(s[10] / s[7] / L) for s in sols]; qs = [abs(complex(s[5], s[11])) for s in sols]
            rec.update(y_over_L=sorted(set(round(y, 5) for y in ys)), max_abs_q=max(qs), max_abs_Phi=max(abs(complex(s[4], s[10])) for s in sols),
                       n_with_q_nonzero=sum(1 for q in qs if q > 1e-4))
        out[nm] = rec
    return out
