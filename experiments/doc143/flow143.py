"""Doc 143: scaled Hitchin flow for U(2)-invariant swap-even G2 structures on R+ x CP3, pseudo-spectral in Sp(2) harmonics.
Variables: a = alpha / t^3 (3-form), b = beta / t^2 (2-form) on slices t = const, tau = log t:
    da/dtau = d b - 3 a ,   db/dtau = L_b^{-1}( d hat(a) ) - 2 b      (phi = alpha + dt ^ beta, psi = 1/2 beta^2 + dt ^ hat(alpha))
Fixed point (AW cone): a = ReOmega, b = -omega. Originator: Shawn Dykes. Criteria: criteria143.json (85f3bc5)."""
import sys, os, math, itertools, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import basis143 as BB
nk = BB.nk; G = nk.G; E = nk.E
J0, OM, REO, IMO = nk.nk_structure(1)


def full_basis(k):
    T = np.zeros((E.dim[k],) + (6,) * k)
    for p, t in enumerate(E.basis[k]):
        for perm in itertools.permutations(range(k)):
            sgn = round(np.linalg.det(np.eye(k)[list(perm)]))
            T[(p,) + tuple(t[i] for i in perm)] = sgn
    return T


T3 = full_basis(3)
EPS6 = np.zeros((6,) * 6)
for perm in itertools.permutations(range(6)): EPS6[perm] = round(np.linalg.det(np.eye(6)[list(perm)]))
EK = np.einsum('iabcde,pjab,qcde->ijpq', EPS6, T3, T3) / 12.0
EK = (EK + EK.transpose(0, 1, 3, 2)) / 2
# hat: component r=(a,b,c), a<b<c :  sum_d J[d,a] rho_{d b c}
MJ = np.zeros((20, 6, 6, 20))
for r, (a, b, c) in enumerate(E.basis[3]):
    for d in range(6):
        MJ[r, d, a, :] = T3[:, d, b, c]
WL = np.zeros((15, 15, 15))           # (b ^ x)_q = WL[q, m, p] b_p x_m
for p in range(15):
    e = np.zeros(15); e[p] = 1
    WL[:, :, p] = E.wedge_form(e, 2, 2)
W24 = lambda b1, b2: np.einsum('qmp,sp,sm->sq', WL, b1, b2)


# ---------- truncated power series (order axis first) ----------
def conv2(fn, A, B):
    n = A.shape[0]
    return np.array([sum(fn(A[i], B[k - i]) for i in range(k + 1)) for k in range(n)])


def spow(u, alpha):
    n = u.shape[0]; f = np.zeros_like(u); f[0] = u[0] ** alpha
    for m in range(1, n):
        f[m] = sum((alpha * k - (m - k)) * u[k] * f[m - k] for k in range(1, m + 1)) / (m * u[0])
    return f


HAT_SIGN = None


def K_of(r1, r2): return np.einsum('ijpq,sp,sq->sij', EK, r1, r2)


def hat_series(R):
    """R: (order, Ns, 20) -> hat(R) series, and lambda series"""
    K = conv2(K_of, R, R)
    lam = conv2(lambda X, Y: np.einsum('sij,sji->s', X, Y), K, K) / 6.0
    v = spow(-lam, -0.5)
    Jm = conv2(lambda x, Y: x[:, None, None] * Y, v, K)
    H = conv2(lambda Jx, Rx: np.einsum('rdap,sda,sp->sr', MJ, Jx, Rx), Jm, R)
    return HAT_SIGN * H, lam, Jm


def linv_series(Bs, Ys):
    """solve b ^ x = y order by order: Bs (order, Ns, 15), Ys (order, Ns, 15)"""
    n = Bs.shape[0]
    L = np.einsum('qmp,ksp->ksqm', WL, Bs)          # (order, Ns, 15, 15)
    X = np.zeros_like(Ys)
    for m in range(n):
        rhs = Ys[m] - sum(np.einsum('sqm,sm->sq', L[k], X[m - k]) for k in range(1, m + 1)) if m else Ys[0]
        X[m] = np.linalg.solve(L[0], rhs[..., None])[..., 0]
    return X, L[0]


def _calibrate():
    global HAT_SIGN
    HAT_SIGN = 1.0
    h, lam, Jm = hat_series(REO[None, None, :])
    err_p, err_m = np.abs(h[0, 0] - IMO).max(), np.abs(h[0, 0] + IMO).max()
    HAT_SIGN = 1.0 if err_p < err_m else -1.0
    return dict(hat_minus_IMO=float(min(err_p, err_m)), sign=HAT_SIGN, lambda_cone=float(lam[0, 0]),
                J_vs_repo=float(min(np.abs(Jm[0, 0] - J0).max(), np.abs(Jm[0, 0] + J0).max())))


CAL = _calibrate()


class Flow:
    def __init__(self, basis, sign=1.0):
        self.B = basis; self.sign = sign          # sign = -1 gives the deliberately wrong flow (must-fail control)
        self.n3 = basis.deg[3]["n"]; self.n2 = basis.deg[2]["n"]; self.n = self.n3 + self.n2
        self.Xstar = np.concatenate([basis.proj(3, np.tile(REO, (basis.Ns, 1))), basis.proj(2, np.tile(-OM, (basis.Ns, 1)))])
        self.alias = []

    def split(self, X): return X[..., :self.n3], X[..., self.n3:]

    def F_series(self, Xs):
        """Xs: (order, n) -> F series (order, n)"""
        B = self.B; order = Xs.shape[0]
        a, b = self.split(Xs)
        av = np.array([B.eval(3, a[k]) for k in range(order)]); bv = np.array([B.eval(2, b[k]) for k in range(order)])
        H, lam, _ = hat_series(av)
        hc = np.array([B.proj(3, H[k]) for k in range(order)])
        dh = hc @ B.D[3].T
        dhv = np.array([B.eval(4, dh[k]) for k in range(order)])
        Xv, L0 = linv_series(bv, dhv)
        xc = np.array([B.proj(2, Xv[k]) for k in range(order)])
        Fa = self.sign * (b @ B.D[2].T) - 3 * a
        Fb = xc - 2 * b
        return np.concatenate([Fa, Fb], axis=-1)

    def F(self, tau, X): return self.F_series(X[None])[0]

    def DF(self, X0=None):
        X0 = self.Xstar if X0 is None else X0
        M = np.zeros((self.n, self.n))
        for j in range(self.n):
            e = np.zeros(self.n); e[j] = 1
            M[:, j] = self.F_series(np.array([X0, e]))[1]
        return M

    def constraint_lin(self, X0=None):
        """linearised constraints (d a, d(b^2)) at X0"""
        X0 = self.Xstar if X0 is None else X0
        B = self.B; a0, b0 = self.split(X0); bv0 = B.eval(2, b0)
        rows = []
        Cm = np.zeros((B.deg[4]["n"] + B.deg[5]["n"], self.n))
        Cm[:B.deg[4]["n"], :self.n3] = B.D[3]
        for j in range(self.n2):
            e = np.zeros(self.n2); e[j] = 1
            w = 2 * W24(bv0, B.eval(2, e))
            Cm[B.deg[4]["n"]:, self.n3 + j] = B.D[4] @ B.proj(4, w)
        return Cm

    def diagnostics(self, X, t=None):
        B = self.B; a, b = self.split(X)
        av, bv = B.eval(3, a), B.eval(2, b)
        H, lam, Jm = hat_series(av[None])
        da = B.D[3] @ a
        b2 = B.proj(4, W24(bv, bv)); db2 = B.D[4] @ b2
        L = np.einsum('qmp,sp->sqm', WL, bv); cond = np.linalg.cond(L)
        return dict(lam_max=float(lam[0].max()), lam_min=float(lam[0].min()), cond_max=float(cond.max()),
                    da_rel=float(np.linalg.norm(da) / max(np.linalg.norm(a), 1e-300)),
                    db2_rel=float(np.linalg.norm(db2) / max(np.linalg.norm(b2), 1e-300)), norm=float(np.linalg.norm(X)))

    def metric6(self, X):
        """scaled slice metric at the samples: g(u,v) = s * b(u, J v) with J from a; s fixed so the cone gives the identity"""
        B = self.B; a, b = self.split(X)
        av, bv = B.eval(3, a), B.eval(2, b)
        _, lam, Jm = hat_series(av[None])
        Bm = np.zeros((B.Ns, 6, 6))
        for p, (i, j) in enumerate(E.basis[2]): Bm[:, i, j] = bv[:, p]; Bm[:, j, i] = -bv[:, p]
        g = np.einsum('sik,skj->sij', Bm, Jm[0])
        return g

    def gauge_metric_sign(self):
        g = self.metric6(self.Xstar)
        s = 1.0 if np.abs(g[0] - np.eye(6)).max() < np.abs(g[0] + np.eye(6)).max() else -1.0
        return s, float(min(np.abs(g[0] - np.eye(6)).max(), np.abs(g[0] + np.eye(6)).max()))


# ======================= sigma formulation (constraints exact) =======================
def omega_series(Ss, guess, iters=30):
    """solve 1/2 w^w = sigma order by order. Ss: (order, Ns, 15) 4-form series; guess: (Ns, 15) near the right root"""
    w = guess.copy()
    for it in range(iters):
        f = 0.5 * W24(w, w) - Ss[0]
        L = np.einsum('qmp,sp->sqm', WL, w)
        dw = np.linalg.solve(L, f[..., None])[..., 0]
        w = w - dw
        if np.abs(dw).max() < 1e-15 * max(1.0, np.abs(w).max()): break
    n = Ss.shape[0]; Ws = np.zeros_like(Ss); Ws[0] = w
    L0 = np.einsum('qmp,sp->sqm', WL, w)
    for m in range(1, n):
        rhs = Ss[m] - 0.5 * sum(W24(Ws[i], Ws[m - i]) for i in range(1, m))
        Ws[m] = np.linalg.solve(L0, rhs[..., None])[..., 0]
    return Ws, L0


class Flow2:
    """state Y = (a in closed 3-forms, s = sigma/t^4 in closed 4-forms):  da/dtau = d w(s) - 3a,  ds/dtau = d hat(a) - 4 s"""
    def __init__(self, basis, sign=1.0):
        self.B = basis; self.sign = sign
        self.n3 = basis.deg[3]["n"]; self.n4 = basis.deg[4]["n"]; self.n = self.n3 + self.n4
        Ns = basis.Ns
        self.Ystar = np.concatenate([basis.proj(3, np.tile(REO, (Ns, 1))), basis.proj(4, np.tile(0.5 * W24(-OM[None], -OM[None])[0], (Ns, 1)))])
        self._wguess = np.tile(-OM, (Ns, 1))

    def split(self, Y): return Y[..., :self.n3], Y[..., self.n3:]

    def from_ab(self, a, b):
        bv = self.B.eval(2, b)
        return np.concatenate([a, self.B.proj(4, 0.5 * W24(bv, bv))])

    def F_series(self, Ys, update_guess=False):
        B = self.B; order = Ys.shape[0]
        a, s = self.split(Ys)
        av = np.array([B.eval(3, a[k]) for k in range(order)]); sv = np.array([B.eval(4, s[k]) for k in range(order)])
        H, lam, _ = hat_series(av)
        hc = np.array([B.proj(3, H[k]) for k in range(order)])
        Ws, L0 = omega_series(sv, self._wguess)
        if update_guess: self._wguess = Ws[0].copy()
        wc = np.array([B.proj(2, Ws[k]) for k in range(order)])
        Fa = self.sign * (wc @ B.D[2].T) - 3 * a
        Fs = hc @ B.D[3].T - 4 * s
        return np.concatenate([Fa, Fs], axis=-1)

    def F(self, tau, Y):
        try:
            out = self.F_series(Y[None])[0]
        except np.linalg.LinAlgError:
            out = np.full(self.n, np.nan)            # degenerate omega (Lefschetz map singular): let the integrator reject the step
        return out

    def DF(self, Y0=None):
        Y0 = self.Ystar if Y0 is None else Y0
        M = np.zeros((self.n, self.n))
        for j in range(self.n):
            e = np.zeros(self.n); e[j] = 1
            M[:, j] = self.F_series(np.array([Y0, e]))[1]
        return M

    def closed_basis(self):
        Na = BB.null(self.B.D[3].astype(complex), 1e-9).real; Ns_ = BB.null(self.B.D[4].astype(complex), 1e-9).real
        N = np.zeros((self.n, Na.shape[1] + Ns_.shape[1]))
        N[:self.n3, :Na.shape[1]] = Na; N[self.n3:, Na.shape[1]:] = Ns_
        q, _ = np.linalg.qr(N); return q

    def fields(self, Y):
        a, s = self.split(Y); av, sv = self.B.eval(3, a), self.B.eval(4, s)
        Ws, L0 = omega_series(sv[None], self._wguess)
        return av, Ws[0], L0

    def diagnostics(self, Y):
        av, wv, L0 = self.fields(Y); a, s = self.split(Y)
        H, lam, Jm = hat_series(av[None])
        compat = np.abs(np.einsum('qmp,sp,sm->sq', np.zeros((0, 0, 0)), wv, wv)) if False else None
        # compatibility: w ^ a = 0 (5-form) and normalisation hat(a)^a = (2/3) w^3 (ratio)
        w5 = np.array([E.wedge_form(wv[i], 2, 3) @ av[i] for i in range(len(wv))])
        aa = np.array([E.wedge_form(av[i], 3, 3) @ H[0, i] for i in range(len(wv))])[:, 0]
        w3 = np.array([E.wedge_form(wv[i], 2, 4) @ (0.5 * W24(wv[i][None], wv[i][None])[0]) for i in range(len(wv))])[:, 0] * 2
        ratio = aa / w3
        r0 = getattr(self, "_ratio0", None)
        return dict(lam_max=float(lam[0].max()), lam_min=float(lam[0].min()), cond_max=float(np.linalg.cond(L0).max()),
                    da_rel=float(np.linalg.norm(self.B.D[3] @ a) / max(np.linalg.norm(a), 1e-300)),
                    ds_rel=float(np.linalg.norm(self.B.D[4] @ s) / max(np.linalg.norm(s), 1e-300)),
                    compat_wedge=float(np.abs(w5).max() / max(np.abs(av).max() * np.abs(wv).max(), 1e-300)),
                    norm_ratio_min=float(ratio.min()), norm_ratio_max=float(ratio.max()), norm=float(np.linalg.norm(Y)))

    def metric6(self, Y):
        av, wv, _ = self.fields(Y)
        _, lam, Jm = hat_series(av[None])
        Bm = np.zeros((self.B.Ns, 6, 6))
        for p, (i, j) in enumerate(E.basis[2]): Bm[:, i, j] = wv[:, p]; Bm[:, j, i] = -wv[:, p]
        return np.einsum('sik,skj->sij', Bm, Jm[0])

    def gauge_metric_sign(self):
        g = self.metric6(self.Ystar)
        s = 1.0 if np.abs(g[0] - np.eye(6)).max() < np.abs(g[0] + np.eye(6)).max() else -1.0
        return s, float(min(np.abs(g[0] - np.eye(6)).max(), np.abs(g[0] + np.eye(6)).max()))
