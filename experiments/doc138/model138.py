"""Doc 138 model: K variants, W variants and V, written once for two backends (numpy and mpmath).
Originator: Shawn Dykes. Criteria: experiments/doc138/criteria138.json (pre-registered, commit 16484e7)."""
import math, cmath
import numpy as np
import mpmath as mp
import sympy as sp

s0, v1, v2, v3, u = sp.symbols("s0 v1 v2 v3 u", real=True)
Y = [s0, v1, v2, v3, u]
xi_s, eps_s = sp.symbols("xi eps", real=True)
X = s0 - sp.Rational(1, 4) * u**2 / v1
VOL = X**sp.Rational(4, 3) * (v1 * v2 * v3)**sp.Rational(1, 3)
KEXPR = {
    "base": -4 * sp.log(X) - sp.log(v1) - sp.log(v2) - sp.log(v3),
    "xi": -3 * sp.log(VOL + xi_s),
    "loop": -4 * sp.log(X) - sp.log(v1) - sp.log(v2) - sp.log(v3) + eps_s * (1 / X + 1 / v1 + 1 / v2 + 1 / v3),
    "ctrl": -sp.log(s0) - sp.log(v1) - sp.log(v2) - sp.log(v3) + u**2,      # symmetric control: T0 <-> T1
}
_LAM = {}


def kfuncs(kind, lib):
    key = (kind, lib)
    if key not in _LAM:
        e = KEXPR[kind]; args = Y + [xi_s, eps_s]
        mod = "numpy" if lib == "np" else "mpmath"
        _LAM[key] = (sp.lambdify(args, e, mod), sp.lambdify(args, [sp.diff(e, q) for q in Y], mod),
                     sp.lambdify(args, [[sp.diff(e, a, b) for b in Y] for a in Y], mod))
    return _LAM[key]


class Lib:
    def __init__(self, name):
        self.name = name
        if name == "np":
            self.exp, self.log, self.pi, self.j = cmath.exp, math.log, math.pi, 1j
        else:
            self.exp, self.log, self.pi, self.j = mp.exp, mp.log, mp.pi, mp.mpc(0, 1)

    def cplx(self, a, b): return complex(a, b) if self.name == "np" else mp.mpc(a, b)

    def solve(self, A, b):
        if self.name == "np": return np.linalg.solve(np.array(A, float), np.array(b, complex))
        return mp.lu_solve(mp.matrix(A), mp.matrix(b))


NP, MP = Lib("np"), Lib("mp")
NT = 30


def thetas4(tau, L):
    t2 = 2 * sum(L.exp(L.j * L.pi * tau * (n + 0.5) ** 2) for n in range(NT))
    t3 = 1 + 2 * sum(L.exp(L.j * L.pi * tau * n * n) for n in range(1, NT))
    t4 = 1 + 2 * sum((-1) ** n * L.exp(L.j * L.pi * tau * n * n) for n in range(1, NT))
    return t2 ** 4, t3 ** 4, t4 ** 4


def ek(tau, k, L):
    t2, t3, t4 = thetas4(tau, L); c = -0.25
    return {"w1": c * (t3 + t4) / 3, "w1+w2": c * (t2 - t4) / 3, "w2": -c * (t2 + t3) / 3}[k]


def eta(tau, L):
    p = 1
    for n in range(1, 4 * NT): p = p * (1 - L.exp(2 * L.j * L.pi * tau * n))
    return L.exp(L.j * L.pi * tau / 12) * p


class Model:
    """params: dict with c, N0, Na(3), ND, and optional gluino (A, k, h), race (A0, N1, B0, N2, A1, M1),
    K kind ('base'|'xi'|'loop'|'ctrl'), xi, eps, uplift (D, p), ctrlW (symmetric control superpotential)."""
    def __init__(self, **p):
        self.p = dict(c=0.0, N0=0.0, Na=(0.0, 0.0, 0.0), ND=0.0, K="base", xi=0.0, eps=0.0)
        self.p.update(p)

    def ok(self, x):
        if self.p["K"] == "ctrl": return min(x[5], x[6], x[7], x[8]) > 0.05
        return min(x[5], x[6], x[7], x[8]) > 0.05 and x[5] - 0.25 * x[9] ** 2 / x[6] > 0.05

    def W(self, z, L):
        p = self.p; T0, T1, T2, T3, Ph = z
        if p.get("ctrlW"):
            a = p["ctrlW"]
            return a[0] + a[1] * (T0 + T1) + a[2] * (T2 + T3) + a[3] * (L.exp(2 * L.j * L.pi * T0) + L.exp(2 * L.j * L.pi * T1)) + a[4] * Ph ** 2 + a[5] * T0 * T1
        w = p["c"] + p["N0"] * T0 + p["Na"][0] * T1 + p["Na"][1] * T2 + p["Na"][2] * T3 + p["ND"] * Ph ** 2 / T1
        if "gluino" in p:
            A, k, h = p["gluino"]
            hh = 1 if h == "1" else eta(T0, L) ** (-12)
            w = w + A * hh * ek(T0, k, L) / (T1 * T2 * T3)
        if "race" in p:
            A0, N1, B0, N2, A1, M1 = p["race"]
            w = w + A0 * L.exp(2 * L.j * L.pi * T0 / N1) + B0 * L.exp(2 * L.j * L.pi * T0 / N2) + A1 * L.exp(2 * L.j * L.pi * T1 / M1)
        return w

    def dW(self, z, L):
        if L.name == "np":
            h = 1e-3; out = []
            for i in range(5):
                zp = list(z); zm = list(z); zp[i] += h; zm[i] -= h
                zp2 = list(z); zm2 = list(z); zp2[i] += 2 * h; zm2[i] -= 2 * h
                out.append((8 * (self.W(zp, L) - self.W(zm, L)) - (self.W(zp2, L) - self.W(zm2, L))) / (12 * h))
            return out
        out = []
        for i in range(5):
            def f(t, i=i):
                zz = list(z); zz[i] = t; return self.W(zz, L)
            out.append(mp.diff(f, z[i]))
        return out

    def V(self, x, L=NP):
        if not self.ok([float(t) for t in x]): return float("nan") if L.name == "np" else mp.nan
        p = self.p; Kf, dKf, ddKf = kfuncs(p["K"], L.name)
        y = list(x[5:]) + [p["xi"], p["eps"]]
        z = [L.cplx(x[i], x[5 + i]) for i in range(5)]
        w = self.W(z, L); d = self.dW(z, L); dK = dKf(*y)
        F = [d[i] - 0.5 * L.j * dK[i] * w for i in range(5)]
        Kij = [[0.25 * t for t in row] for row in ddKf(*y)]
        Fc = [f.conjugate() if L.name == "np" else mp.conj(f) for f in F]
        sol = L.solve(Kij, Fc)
        quad = sum(F[i] * sol[i] for i in range(5))
        val = L.exp(Kf(*y)) * ((quad.real if L.name == "np" else mp.re(quad)) - 3 * abs(w) ** 2)
        if "uplift" in p:
            D, pw = p["uplift"]; Xv = x[5] - 0.25 * x[9] ** 2 / x[6]
            val = val + D / Xv ** pw
        return float(val.real) if L.name == "np" else mp.re(val)


def grad_np(M, x, h=2e-3):
    x = np.asarray(x, float)
    def g(hh):
        out = np.zeros(10)
        for i in range(10):
            e = np.zeros(10); e[i] = hh
            out[i] = (M.V(x + e) - M.V(x - e)) / (2 * hh)
        return out
    return (4 * g(h / 2) - g(h)) / 3


def grad_mp(M, x, dps=30):
    with mp.workdps(dps):
        xm = [mp.mpf(float(t)) for t in x]; out = []
        for i in range(10):
            def f(t, i=i):
                xx = list(xm); xx[i] = t; return M.V(xx, MP)
            out.append(float(mp.diff(f, xm[i])))
    return np.array(out)


# ---------- SL(2,Z) utilities ----------
def reduce_fd(tau):
    """Reduce to the standard fundamental domain; returns (tau_F, g) with tau_F = g(tau)."""
    g = np.eye(2, dtype=int); t = complex(tau)
    for _ in range(200):
        n = math.floor(t.real + 0.5)
        t -= n; g = np.array([[1, -n], [0, 1]]) @ g
        if abs(t) < 1 - 1e-12:
            t = -1 / t; g = np.array([[0, -1], [1, 0]]) @ g
        else:
            break
    return t, g


def mob(g, z): return (g[0, 0] * z + g[0, 1]) / (g[1, 0] * z + g[1, 1])


def jinv_np(tau):
    t2, t3, t4 = thetas4(tau, NP)
    num = (t2 + t3 + t4) ** 3 if False else None
    # j = 256 (1 - l + l^2)^3 / (l^2 (1 - l)^2), lambda = t2/t3 (4th powers)
    lam = t2 / t3
    return 256 * (1 - lam + lam ** 2) ** 3 / (lam ** 2 * (1 - lam) ** 2)
