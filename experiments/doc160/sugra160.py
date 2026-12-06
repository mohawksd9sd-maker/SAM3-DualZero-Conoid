"""Doc 160 core: the supergravity toy with the image-summed triangle Yukawa. Originator: Shawn Dykes.
z = [T0,T1,T2,T3,Phi,Q1,Q2,Q3]; x = [Re z (8), Im z (8)]."""
import math
import numpy as np
from scipy.optimize import least_squares

K_OPEN = 0.25
MM = np.arange(-15, 16)
CH = np.array([[1, 0, -1], [-1, 1, 0]], float)      # two independent U(1) charge rows on (Q1,Q2,Q3)


def Yfun(P, T, img=True):
    if not img:
        e = np.exp(1j * P * P / T); return e, 2j * P / T * e, -1j * P * P / T**2 * e
    e = np.exp(1j * (P + MM * T)**2 / T)
    return e.sum(), (2j * (P + MM * T) / T * e).sum(), (1j * (MM**2 - P * P / T**2) * e).sum()


class Model:
    def __init__(self, c=0.0, N0=0.0, Na=(0, 0, 0), ND=0.0, img=True, a=None, xi=None):
        self.c, self.N0, self.Na, self.ND, self.img = complex(c), N0, np.array(Na, float), ND, img
        self.a = None if a is None else np.array(a, float)          # (a0,a1,a2,a3) matter-metric weights
        self.xi = None if xi is None else np.array(xi, float)

    def fluxes(self):
        return np.array([self.c.real, self.N0, *self.Na, self.ND])

    def parts(self, x):
        z = x[:8] + 1j * x[8:]; s0, v1, v2, v3, u = x[8:13]
        X = s0 - K_OPEN * u * u / v1
        return z, (s0, v1, v2, v3, u), X

    def ok(self, x):
        z, (s0, v1, v2, v3, u), X = self.parts(x)
        return min(v1, v2, v3) > 0.05 and X > 0.05 and s0 > 0 and max(s0, v1, v2, v3) < 100   # bounded volumes: excludes asymptotic runaway

    def Zfun(self, im, X):
        if self.a is None: return 1.0, np.zeros(5)
        s0, v1, v2, v3, u = im
        a0, a1, a2, a3 = self.a
        Z = X**(-a0) * v1**(-a1) * v2**(-a2) * v3**(-a3)
        dl = np.array([-a0 / X, -a0 * (K_OPEN * u * u / v1**2) / X - a1 / v1, -a2 / v2, -a3 / v3, 2 * K_OPEN * a0 * u / (X * v1)])
        return Z, dl

    def W_and_dW(self, z):
        T0, T1, T2, T3, P, Q1, Q2, Q3 = z
        Y, YP, YT = Yfun(P, T1, self.img); M = Q1 * Q2 * Q3
        W = self.c + self.N0 * T0 + self.Na @ np.array([T1, T2, T3]) + self.ND * P * P / T1 + Y * M
        dW = np.array([self.N0, self.Na[0] - self.ND * P * P / T1**2 + YT * M, self.Na[1], self.Na[2], 2 * self.ND * P / T1 + YP * M,
                       Y * Q2 * Q3, Y * Q1 * Q3, Y * Q1 * Q2])
        return W, dW, Y

    def F(self, x):
        z, im, X = self.parts(x); s0, v1, v2, v3, u = im
        W, dW, Y = self.W_and_dW(z); Q = z[5:8]; S = float(np.sum(abs(Q)**2))
        dgeo = np.array([-4 / X, -4 / X * (K_OPEN * u * u / v1**2) - 1 / v1, -1 / v2, -1 / v3, 2 * u / (X * v1) if abs(K_OPEN - 0.25) < 1e-15 else 8 * K_OPEN * u / (X * v1)])
        Z, dl = self.Zfun(im, X)
        Km = -0.5j * (dgeo + Z * S * dl)
        KQ = Z * np.conj(Q)
        return dW + np.r_[Km, KQ] * W, W, Y, Z

    def res(self, x):
        if not self.ok(x): return np.full(16 + (2 if self.xi is not None else 0), 1e3)
        try:
            f, W, Y, Z = self.F(x)
        except (OverflowError, FloatingPointError, ZeroDivisionError):
            return np.full(16 + (2 if self.xi is not None else 0), 1e3)
        if not np.all(np.isfinite(f)): return np.full(16 + (2 if self.xi is not None else 0), 1e3)
        out = np.r_[f.real, f.imag]
        if self.xi is not None:
            z = x[:8] + 1j * x[8:]; Q = z[5:8]; _, im, X = self.parts(x); Zv, _ = self.Zfun(im, X)
            out = np.r_[out, CH @ (Zv * abs(Q)**2) - self.xi]
        return out


def start(rng):
    t1i = rng.uniform(0.6, 2.2)
    z = np.array([rng.normal(0, .6) + 1j * rng.uniform(1.5, 6), rng.normal(0, .6) + 1j * t1i, rng.normal(0, .5) + 1j * rng.uniform(.6, 2.2),
                  rng.normal(0, .5) + 1j * rng.uniform(.6, 2.2), rng.uniform(-1, 3) + 1j * rng.uniform(-.3, 1.3) * t1i,
                  *(rng.uniform(.3, 1.5, 3) * np.exp(2j * math.pi * rng.random(3)))])
    return np.r_[z.real, z.imag]


def solve(model, rng, nstarts, qmin=1e-3, nfev=300, require_q=True):
    sols = []
    for _ in range(nstarts):
        r = least_squares(model.res, start(rng), method="lm", xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=nfev * 17)
        if model.ok(r.x) and np.max(np.abs(r.fun)) < 1e-9:
            z = r.x[:8] + 1j * r.x[8:]
            if (not require_q) or np.all(abs(z[5:8]) > qmin): sols.append(r.x)
    return sols


def position(x):
    return float((x[12] / x[9]) % 1.0)


def describe(sols):
    pos = [position(s) for s in sols]
    return dict(n=len(sols), pos_half=sum(1 for p in pos if abs(p - 0.5) < 1e-8), pos_zero=sum(1 for p in pos if min(p, 1 - p) < 1e-8),
                pos_other=sum(1 for p in pos if abs(p - 0.5) >= 1e-8 and min(p, 1 - p) >= 1e-8),
                other_positions=sorted(set(round(p, 4) for p in pos if abs(p - 0.5) >= 1e-8 and min(p, 1 - p) >= 1e-8))[:6])


def sample_fluxes(rng, variant):
    c = rng.uniform(-3, 3); N0 = rng.uniform(.3, 2); Na = rng.uniform(.3, 2, 3); ND = rng.uniform(.3, 2)
    kw = {}
    if variant == "V2": ND = -K_OPEN * N0
    if variant == "V5": c = c + 1j * rng.uniform(-3, 3)
    if variant == "V3": kw["a"] = rng.uniform(0, 1, 4)
    if variant == "V3s": kw["a"] = 0.1 * rng.uniform(0, 1, 4)     # supplementary, added after the V3 result (not pre-registered)
    if variant == "V4": kw["xi"] = rng.uniform(-.5, .5, 2)
    return dict(c=c, N0=N0, Na=Na, ND=ND, **kw)


def joint_codim(model, x, complex_c=False):
    """way 2 codimension: rank of the flux block of the null space of d(F)/d(moduli, fluxes)."""
    phi0 = np.r_[model.c.real, model.N0, model.Na, model.ND]
    if complex_c: phi0 = np.r_[phi0, model.c.imag]
    def make(phi):
        c = phi[0] + (1j * phi[6] if complex_c else 0)
        return Model(c=c, N0=phi[1], Na=phi[2:5], ND=phi[5], img=model.img, a=model.a, xi=model.xi)
    def f(w):
        return make(w[16:]).res(w[:16])
    w0 = np.r_[x, phi0]; n = len(w0); f0 = f(w0); J = np.zeros((len(f0), n))
    for i in range(n):
        h = 1e-6 * max(1.0, abs(w0[i])); e = np.zeros(n); e[i] = h
        J[:, i] = (f(w0 + e) - f(w0 - e)) / (2 * h)
    U, S, Vt = np.linalg.svd(J); rk = int((S > 1e-7).sum()); Nsp = Vt[rk:].T
    Sm = np.linalg.svd(J[:, :16])[1]; flat_moduli = 16 - int((Sm > 1e-6 * Sm[0]).sum())
    r_flux = int(np.linalg.matrix_rank(Nsp[16:, :], tol=1e-6)) if Nsp.shape[1] else 0
    return dict(null_dim=int(Nsp.shape[1]), flat_in_moduli_alone=int(flat_moduli), flux_rank=r_flux, n_flux=len(phi0), codim=len(phi0) - r_flux)
