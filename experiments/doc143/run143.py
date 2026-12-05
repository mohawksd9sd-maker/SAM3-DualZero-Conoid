"""Doc 143 driver: spectrum, Hitchin-gauge formal series, Bryant-Salamon control, must-fail controls, shooting runs.
Originator: Shawn Dykes. Free, local. Criteria: criteria143.json (85f3bc5)."""
import sys, os, json, math, time, pickle
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "doc142")); sys.path.insert(0, os.path.join(HERE, "..", "doc137c"))
import basis143 as BB, flow143 as FL
import ode142 as O142
import g2alg as A7
SCR = "/workspace/sam3-143-scratch"
GEN = np.diag([1j, 1j, -1j, -1j])
REO, OM, IMO = FL.REO, FL.OM, FL.IMO
WF, WB = O142.WF, O142.WB


def get_basis(C, Ns, seed=143):
    fn = os.path.join(SCR, f"basis_C{C}_N{Ns}_s{seed}.pkl")
    if os.path.exists(fn): return pickle.load(open(fn, "rb"))
    b = BB.Basis(C, Ns, seed)
    for W in b.irreps:
        for key in ("rho", "S"): W.pop(key, None)
    pickle.dump(b, open(fn, "wb")); return b


def owners(fl):
    k2 = 4 if isinstance(fl, FL.Flow2) else 2
    return np.concatenate([fl.B.deg[3]["owner"], fl.B.deg[k2]["owner"]])


def star(fl): return fl.Ystar if isinstance(fl, FL.Flow2) else fl.Xstar


def spectrum2(fl, M):
    """Flow2: per-irrep spectrum on the closed subspace (d a = 0, d s = 0) and on the full block"""
    own = owners(fl); out = {}
    offb = max((np.abs(M[np.ix_(own == i, own != i)]).max() for i in range(len(fl.B.irreps))), default=0.0)
    o3, o4 = fl.B.deg[3]["owner"], fl.B.deg[4]["owner"]
    for wi, W in enumerate(fl.B.irreps):
        i3 = np.where(o3 == wi)[0]; i4 = np.where(o4 == wi)[0]
        Na = BB.null(fl.B.D[3][:, i3].astype(complex), 1e-9).real if len(i3) else np.zeros((0, 0))
        Nb = BB.null(fl.B.D[4][:, i4].astype(complex), 1e-9).real if len(i4) else np.zeros((0, 0))
        N = np.zeros((fl.n, Na.shape[1] + Nb.shape[1])); N[i3, :Na.shape[1]] = Na; N[fl.n3 + i4, Na.shape[1]:] = Nb
        N, _ = np.linalg.qr(N)
        ev = np.linalg.eigvals(N.T @ M @ N)
        out[str(W["label"])] = dict(closed_subspace=sorted(np.round(ev.real, 6).tolist()), max_imag=float(np.abs(ev.imag).max()),
                                    invariance=float(np.linalg.norm(M @ N - N @ (N.T @ M @ N))))
    return out, float(offb)


def spectrum(fl, M=None):
    M = fl.DF() if M is None else M; Cm = fl.constraint_lin(); own = owners(fl); out = {}
    offb = max((np.abs(M[np.ix_(own == i, own != i)]).max() for i in range(len(fl.B.irreps))), default=0.0)
    for wi, W in enumerate(fl.B.irreps):
        idx = np.where(own == wi)[0]; Mb = M[np.ix_(idx, idx)]
        N = BB.null(Cm[:, idx].astype(complex), 1e-9).real; N, _ = np.linalg.qr(N)
        ev = np.linalg.eigvals(N.T @ Mb @ N)
        out[str(W["label"])] = dict(on_constraint_surface=sorted(np.round(ev.real, 6).tolist()), max_imag=float(np.abs(ev.imag).max()),
                                    invariance=float(np.linalg.norm(Mb @ N - N @ (N.T @ Mb @ N))))
    return out, float(offb), M


def complex_coeffs(fl, X):
    """complex coefficient matrices per (part, irrep) of a state vector"""
    k2 = 4 if isinstance(fl, FL.Flow2) else 2
    out = {}
    for part, k, xs in (("a", 3, X[:fl.n3]), ("s", k2, X[fl.n3:])):
        d = fl.B.deg[k]
        for r, (w, c) in enumerate(zip(d["owner"], d["coef"])):
            out[(part, int(w))] = out.get((part, int(w)), 0) + xs[r] * c
    return out


def series(fl, M, order=3):
    own = owners(fl); lab = [str(W["label"]) for W in fl.B.irreps]
    i20 = lab.index("(2, 0)"); idx = np.where(own == i20)[0]
    ev, V = np.linalg.eig(M[np.ix_(idx, idx)])
    j = int(np.argmin(np.abs(ev - 1))); assert abs(ev[j] - 1) < 1e-8
    x1 = np.zeros(fl.n); x1[idx] = V[:, j].real
    # sample-independent normalisation: Frobenius norm of the complex (homH x invariant-vector) coefficients (Schur L2 norm)
    Cx = complex_coeffs(fl, x1)
    nrm = math.sqrt(sum(np.sum(np.abs(c) ** 2) for c in Cx.values())); x1 /= nrm
    Cx = complex_coeffs(fl, x1); ca = Cx[("a", i20)].ravel()
    x1 *= np.sign(ca[np.argmax(np.abs(ca))].real)
    if isinstance(fl, FL.Flow2):
        a1_, s1_ = fl.split(x1)
        cres = float(np.linalg.norm(fl.B.D[3] @ a1_) + np.linalg.norm(fl.B.D[4] @ s1_))
    else:
        cres = float(np.linalg.norm(fl.constraint_lin() @ x1))
    rec = {"X1_eigen_residual": float(np.linalg.norm(M @ x1 - x1)), "X1_constraint_residual": cres}
    Xs = [star(fl), x1]
    for k in range(2, order + 1):
        Nk = fl.F_series(np.array(Xs + [np.zeros(fl.n)]))[k]
        A = k * np.eye(fl.n) - M
        xk, *_ = np.linalg.lstsq(A, Nk, rcond=None)
        res = float(np.linalg.norm(A @ xk - Nk) / max(np.linalg.norm(Nk), 1e-300))
        sec = {lab[i]: float(np.linalg.norm(Nk[own == i])) for i in range(len(lab)) if np.linalg.norm(Nk[own == i]) > 1e-12}
        rec[f"order{k}"] = dict(residual=res, source_norm=float(np.linalg.norm(Nk)), sectors_reached=sec, min_singular=float(np.linalg.svd(A, compute_uv=False).min()))
        Xs.append(xk)
    chk = {}
    for dl in (0.01, 0.02):
        X = sum(dl ** k * Xs[k] for k in range(order + 1)); dX = sum(k * dl ** k * Xs[k] for k in range(1, order + 1))
        chk[str(dl)] = float(np.linalg.norm(fl.F(0, X) - dX))
    rec["series_defect"] = chk; rec["defect_ratio"] = chk["0.02"] / chk["0.01"]
    return Xs, rec


def bs_state(fl, t):
    Aa, Bb, _ = O142.bs_state(t)
    a = fl.B.proj(3, np.tile(Aa * Bb ** 2 * REO / t ** 3, (fl.B.Ns, 1)))
    b = fl.B.proj(2, np.tile(-(Aa ** 2 * WF + Bb ** 2 * WB) / t ** 2, (fl.B.Ns, 1)))
    if isinstance(fl, FL.Flow2): return fl.from_ab(a, b), Aa, Bb
    return np.concatenate([a, b]), Aa, Bb


def extract_AB(fl, X, t):
    if isinstance(fl, FL.Flow2):
        _, wv, _ = fl.fields(X); bv = wv
    else:
        a, b = fl.split(X); bv = fl.B.eval(2, b)
    c, *_ = np.linalg.lstsq(np.array([WF, WB]).T, -bv[0] * t ** 2, rcond=None)
    return math.sqrt(max(c[0], 0)), math.sqrt(max(c[1], 0))


def bs_control(fl, method, rtol, t0=0.3, t1=10.0):
    X0, A0, B0 = bs_state(fl, t0)
    ts = np.linspace(math.log(t0), math.log(t1), 15)
    sol = solve_ivp(fl.F, (ts[0], ts[-1]), X0, method=method, rtol=rtol, atol=1e-13, t_eval=ts)
    errs = []
    own = owners(fl); i00 = [i for i, W in enumerate(fl.B.irreps) if W["label"] == (0, 0)][0]
    nonzero = float(np.abs(sol.y[own != i00]).max()) if (own != i00).any() else 0.0
    for k, tau in enumerate(sol.t):
        t = math.exp(tau); Ae, Be, _ = O142.bs_state(t); Ax, Bx = extract_AB(fl, sol.y[:, k], t)
        errs.append(max(abs(Ax - Ae) / Ae, abs(Bx - Be) / Be))
    return dict(method=method, rtol=rtol, max_rel_err=float(max(errs)), non_00_max=nonzero, nfev=int(sol.nfev), status=int(sol.status))


def killing(fl):
    if not hasattr(fl, "_K"):
        fl._K = np.array([BB.killing_frame(g, GEN) for (g, X) in fl.B.samples])
    return fl._K


def diag_full(fl, X, tau):
    d = fl.diagnostics(X)
    s, _ = fl.gauge_metric_sign(); g = s * fl.metric6(X)
    K = killing(fl); kn = np.einsum('si,si->s', K, K); mask = kn > 1e-6 * kn.max()
    kl = np.sqrt(np.abs(np.einsum('si,sij,sj->s', K, g, K))[mask] / kn[mask])
    gs = (g + g.transpose(0, 2, 1)) / 2
    try:
        ev = np.linalg.eigvalsh(gs) if np.isfinite(gs).all() else np.array([np.nan])
    except np.linalg.LinAlgError:
        ev = np.array([np.nan])
    if kl.size == 0 or not np.isfinite(kl).all(): kl = np.array([np.nan])
    d.update(tau=float(tau), t=float(math.exp(tau)), circle_scaled_max=float(kl.max()), circle_scaled_min=float(kl.min()),
             metric_eig_min=float(ev.min()), metric_eig_max=float(ev.max()), dist_cone=float(np.linalg.norm(X - star(fl))),
             speed=float(np.linalg.norm(fl.F(tau, X)) / max(np.linalg.norm(X), 1e-300)))
    return d


def shoot(fl, Xs, a1, delta0, method, rtol, tau_max, ndiag=60):
    tau0 = math.log(delta0)
    X0 = sum((a1 * delta0) ** k * Xs[k] for k in range(len(Xs)))
    def ev_lam(tau, X):
        a = fl.split(X)[0]; av = fl.B.eval(3, a)
        _, lam, _ = FL.hat_series(av[None]); return -lam[0].max() - 1e-8
    ev_lam.terminal = True
    def ev_big(tau, X): return 1e6 - np.linalg.norm(X)
    ev_big.terminal = True
    def ev_cond(tau, X):
        if isinstance(fl, FL.Flow2):
            _, bv, _ = fl.fields(X)
        else:
            a, b = fl.split(X); bv = fl.B.eval(2, b)
        L = np.einsum('qmp,sp->sqm', FL.WL, bv)
        return 12 - math.log10(np.linalg.cond(L).max())
    ev_cond.terminal = True
    ts = np.linspace(tau0, tau_max, ndiag)
    t_start = time.time()
    sol = solve_ivp(fl.F, (tau0, tau_max), X0, method=method, rtol=rtol, atol=1e-12, t_eval=ts, events=[ev_lam, ev_big, ev_cond], dense_output=True)
    diags = [diag_full(fl, sol.y[:, k], sol.t[k]) for k in range(len(sol.t))]
    end = dict(status=int(sol.status), tau_end=float(sol.t[-1]), events=[[float(x) for x in e] for e in sol.t_events], message=sol.message,
               nfev=int(sol.nfev), secs=round(time.time() - t_start, 1))
    return sol, diags, end


def c3_check(fl, X, tau, nsamp=30):
    """independent torsion check: 7-d Theta (doc 137c g2alg) vs (1/2 beta^2, hat(alpha)) at samples"""
    t = math.exp(tau)
    if isinstance(fl, FL.Flow2):
        av, wv, _ = fl.fields(X); av, bv = av[:nsamp], wv[:nsamp]
    else:
        a, b = fl.split(X); av, bv = fl.B.eval(3, a)[:nsamp], fl.B.eval(2, b)[:nsamp]
    H, _, _ = FL.hat_series(av[None]); errs = []
    for s in range(nsamp):
        al, be = t ** 3 * av[s], t ** 2 * bv[s]
        phi = A7.emb(3, False) @ al + A7.emb(2, True) @ be
        psi = A7.Theta(phi)
        pred = A7.emb(4, False) @ (0.5 * FL.W24(be[None], be[None])[0]) + A7.emb(3, True) @ (t ** 3 * H[0, s])
        errs.append(np.abs(psi - pred).max() / np.abs(psi).max())
    return float(max(errs))


def series_log(fl, M, x1, order=7, J=2, lvals=(-2.0, -1.0, 0.0, 1.0, 2.0)):
    """Formal series X = sum_k delta^k sum_j (log delta)^j X[k][j]; resonant kernel parts set to zero (min-norm).
    Equations: (k - DF) X[k][j] + (j+1) X[k][j+1] = N[k][j]."""
    n = fl.n; X = [np.zeros((J + 1, n)) for _ in range(order + 1)]
    X[0][0] = star(fl); X[1][0] = x1
    V = np.vander(np.array(lvals), J + 1, increasing=True)
    rec = {}
    for k in range(2, order + 1):
        Ns_ = []
        for l in lvals:
            Xs = [sum(X[m][j] * l ** j for j in range(J + 1)) for m in range(k)] + [np.zeros(n)]
            Ns_.append(fl.F_series(np.array(Xs))[k])
        Ns_ = np.array(Ns_)
        coef, *_ = np.linalg.lstsq(V, Ns_, rcond=None)
        fit = float(np.linalg.norm(V @ coef - Ns_) / max(np.linalg.norm(Ns_), 1e-300))
        A = np.zeros(((J + 1) * n, (J + 1) * n)); rhs = coef.reshape(-1)
        for j in range(J + 1):
            A[j * n:(j + 1) * n, j * n:(j + 1) * n] = k * np.eye(n) - M
            if j < J: A[j * n:(j + 1) * n, (j + 1) * n:(j + 2) * n] = (j + 1) * np.eye(n)
        sol, *_ = np.linalg.lstsq(A, rhs, rcond=None)
        res = float(np.linalg.norm(A @ sol - rhs) / max(np.linalg.norm(rhs), 1e-300))
        X[k] = sol.reshape(J + 1, n)
        rec[f"order{k}"] = dict(residual=res, poly_fit=fit, source_norm=float(np.linalg.norm(coef[0])),
                                log_coefficient_norms=[float(np.linalg.norm(X[k][j])) for j in range(1, J + 1)],
                                source_log_norms=[float(np.linalg.norm(coef[j])) for j in range(1, J + 1)])
    def val(dl):
        l = math.log(abs(dl)); sg = np.sign(dl)
        Xv = sum((dl ** k) * sum(X[k][j] * l ** j for j in range(J + 1)) for k in range(order + 1))
        dX = sum((dl ** k) * sum(X[k][j] * (k * l ** j + (j * l ** (j - 1) if j else 0)) for j in range(J + 1)) for k in range(1, order + 1))
        return Xv, dX
    dfx = {}
    for dl in (0.01, 0.02, 0.04):
        Xv, dX = val(dl); dfx[str(dl)] = float(np.linalg.norm(fl.F(0, Xv) - dX))
    rec["series_defect"] = dfx
    rec["defect_ratio_002_001"] = dfx["0.02"] / dfx["0.01"]
    return X, rec, val


def shoot_from(fl, X0, tau0, method, rtol, tau_max, ndiag=50):
    """like shoot() but from a given initial state"""
    class _S: pass
    def ev_lam(tau, X):
        a = fl.split(X)[0]; av = fl.B.eval(3, a)
        _, lam, _ = FL.hat_series(av[None]); v = -lam[0].max() - 1e-8
        return v if np.isfinite(v) else -1.0
    ev_lam.terminal = True
    def ev_big(tau, X): return 1e6 - np.linalg.norm(X)
    ev_big.terminal = True
    ts = np.linspace(tau0, tau_max, ndiag); t_start = time.time()
    sol = solve_ivp(fl.F, (tau0, tau_max), X0, method=method, rtol=rtol, atol=1e-12, t_eval=ts, events=[ev_lam, ev_big], dense_output=True)
    diags = [diag_full(fl, sol.y[:, k], sol.t[k]) for k in range(len(sol.t))]
    tmax = float(sol.sol.t_max) if sol.sol is not None else float(sol.t[-1])
    end = dict(status=int(sol.status), tau_end=tmax, t_end=float(math.exp(tmax)), tau_last_grid=float(sol.t[-1]),
               events=[[float(x) for x in e] for e in sol.t_events], message=sol.message, nfev=int(sol.nfev), secs=round(time.time() - t_start, 1))
    return sol, diags, end
