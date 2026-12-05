"""Doc 119, part A/B: exact circle quotients of the nearly-Kahler cones C(SU(3)/T^2) and C(CP^3) by the Acharya-Witten
circle, computed with the doc 118 engine (no PDE needed: the tuned configurations ARE the cones).
For each link: metric = -B/12 and Ric = 5g check (Besse 7.38), circle generator normalised to period 2 pi (effective),
fixed components (D6 loci), normal isotropy weights (D6 charge), residual symmetry, circle-length function |K|^2 on the
2D orbit space, and the near-brane exponent of h = 1/|K|^2 against base distance r_perp (base metric g6 = |K| g7)."""
import math, os, sys
import numpy as np
from scipy.linalg import expm, null_space
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "doc118"))
from links118 import build
def ricci_check(S):
    """Ric(X,X) = -1/2 sum|[X,Xi]_m|^2 - 1/2 B(X,X) + 1/4 sum_ij <[Xi,Xj]_m, X>^2 (G unimodular, Besse 7.38)."""
    M = S.M; n = M[0].shape[0]; ip = S.ip; full = S.full()
    def pm(Z): return np.array([ip(Z, B) for B in M])
    def killing(X, Y):  # B(X,Y) = tr(ad X ad Y) on g, via orthonormal basis of g
        return sum(ip(X @ (Y @ E - E @ Y) - (Y @ E - E @ Y) @ X, E) for E in full)
    Ric = np.zeros((6, 6))
    for a in range(6):
        for b in range(6):
            X, Y = M[a], M[b]
            t1 = -0.5 * sum(pm(X @ Xi - Xi @ X) @ pm(Y @ Xi - Xi @ Y) for Xi in M)
            t3 = 0.25 * sum(pm(Xi @ Xj - Xj @ Xi)[a] * pm(Xi @ Xj - Xj @ Xi)[b] for Xi in M for Xj in M)
            Ric[a, b] = t1 - 0.5 * killing(X, Y) + t3
    Bm = np.array([[killing(X, Y) for Y in M] for X in M])
    return dict(ric_minus_5g=float(np.abs(Ric - 5 * np.eye(6)).max()), metric_plus_B_over_12=float(np.abs(np.eye(6) + Bm / 12).max()))
def kvec(S, g, X):
    Y = np.linalg.inv(g) @ X @ g; return np.array([S.ip(Y, B) for B in S.M]), Y
def weights(S, Y):
    """isotropy action of the circle on T_p = m at a fixed point: eigenvalues of ad(Y)|m (+/- i w); signed w on m^{1,0}(J)."""
    A = np.array([[S.ip(Y @ B - B @ Y, C) for B in S.M] for C in S.M])
    w, v = np.linalg.eig(S.J); P = v[:, np.isclose(w, 1j)]            # m^{1,0}
    Ac = np.linalg.lstsq(P, A @ P, rcond=None)[0]
    return sorted(np.round(np.abs(np.linalg.eigvals(A).imag), 10).tolist()), sorted(np.round((np.linalg.eigvals(Ac) / 1j).real, 10).tolist())
def centralizer_dim(S, X):
    full = S.full(); Mx = np.array([[S.ip(X @ E - E @ X, F) for E in full] for F in full]); return int(full.__len__() - np.linalg.matrix_rank(Mx, 1e-9))
def near_exponent(S, g0, X, rng, n=8):
    """geodesics g0 exp(tZ) (naturally reductive normal metric) leaving a fixed point normal to the fixed set: fit
    log h vs log r_perp, r_perp = int |K| d(rho) (base metric g6 = |K| g7 restricted to K-orthogonal directions)."""
    _, Y0 = kvec(S, g0, X)
    A = np.array([[S.ip(Y0 @ B - B @ Y0, C) for B in S.M] for C in S.M]); N = null_space(A @ A.T)
    T = np.linalg.svd(A)[0][:, :4]                                        # normal directions (nonzero weight)
    slopes = []
    for _ in range(n):
        z = T @ rng.normal(size=4); z /= np.linalg.norm(z); Z = sum(z[a] * S.M[a] for a in range(6))
        ts = np.geomspace(1e-4, 1e-2, 41); K2 = []
        for t in ts:
            k, _ = kvec(S, g0 @ expm(t * Z), X); K2.append(k @ k)
        K2 = np.array(K2); K = np.sqrt(K2)
        # r_perp(t) = int_0^t |K| dt' ; |K| ~ c t so integrate with the linear extension below ts[0]
        r = K[0] * ts[0] / 2 + np.concatenate([[0], np.cumsum((K[1:] + K[:-1]) / 2 * np.diff(ts))])
        slopes.append(np.polyfit(np.log(r), np.log(1 / K2), 1)[0])
    return float(min(slopes)), float(max(slopes))
def su3_with_row3(r):
    r = np.asarray(r, complex); r = r / np.linalg.norm(r)
    Q, _ = np.linalg.qr(np.column_stack([r.conj(), np.eye(3)[:, :2] + 0.1j]))
    Q[:, 0] = r.conj()                                                    # Q unitary with first column r^*
    g = Q.conj().T[[1, 2, 0]]                                             # rows: ..., ..., r
    g[0] /= np.linalg.det(g); return g
def flag_part(rng):
    S = build()["F3"]; out = dict(link="SU(3)/T^2"); out.update(ricci_check(S))
    X = 1j * np.diag([1, 1, -2]) / 3                                      # exp(2 pi X) = 1; exp(2 pi X/3)... effective period 2 pi
    w3 = np.exp(2j * np.pi / 3)
    out["exp_2piX_is_central_w3"] = float(np.abs(expm(2 * np.pi * X) - w3 * np.eye(3)).max())      # acts trivially on F3
    out["exp_tX_noncentral_for_t_in_(0,2pi)"] = bool(min(np.abs(np.diff(np.diag(expm(t * X)))).max() for t in np.linspace(0.05, 2 * np.pi - 0.05, 400)) > 1e-3)
    # closed form |K|^2 = p1 p2 + p2 p3 + p3 p1, p = |row 3|^2: check on the orbit-space triangle
    dev = 0.0
    for _ in range(400):
        p = rng.dirichlet([1, 1, 1]); ph = np.exp(2j * np.pi * rng.random(3)); g = su3_with_row3(np.sqrt(p) * ph)
        k, _ = kvec(S, g, X); dev = max(dev, abs(k @ k - (p[0] * p[1] + p[1] * p[2] + p[2] * p[0])))
    out["K2_closed_form_maxdev"] = dev
    comps = []
    for j in range(3):
        r = np.zeros(3); r[j] = 1; g = su3_with_row3(r); k, Y = kvec(S, g, X)
        wa, ws = weights(S, Y)
        comps.append(dict(vertex=j, K_norm=float(np.linalg.norm(k)), abs_weights=wa, signed_weights_J=ws,
                          exponent_range=near_exponent(S, g, X, rng)))
    out["fixed_components"] = comps
    # fixed set = {|K|=0} = vertices of the orbit triangle: count by minimising |K|^2 = sigma2(p) from random starts
    from scipy.optimize import minimize
    sols = set()
    for _ in range(60):
        x0 = rng.random(2)
        f = lambda x: (lambda p: p[0] * p[1] + p[1] * p[2] + p[2] * p[0])(np.abs(np.r_[x, 1]) / np.abs(np.r_[x, 1]).sum())
        res = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16))
        p = np.abs(np.r_[res.x, 1]); p /= p.sum()
        if res.fun < 1e-10: sols.add(int(np.argmax(p)))
    out["n_fixed_components_found"] = len(sols)
    out["residual_symmetry_dim"] = centralizer_dim(S, X) - 1
    # R_c (right mult by the cyclic permutation, phi-preserving, doc 118) commutes with left circle and cycles the vertices
    nc = np.roll(np.eye(3), 1, axis=0); g = su3_with_row3([1, 0, 0]); out["Rc_maps_vertex0_to"] = int(np.argmax(np.abs((g @ nc)[2])))
    g = su3_with_row3([0, 1, 0]); out["Rc_maps_vertex1_to"] = int(np.argmax(np.abs((g @ nc)[2])))
    out["K2_barycentre"] = 1 / 3; out["K2_mean_exact_Dirichlet"] = 0.25
    return out, S
def sp2_with_col1(S, v):
    """g in Sp(2) (4x4, g^T Om g = Om, unitary) with g e1 = v."""
    Om = S.Om4; v = v / np.linalg.norm(v); jv = Om @ v.conj()
    for _ in range(50):
        w = np.random.default_rng(7).normal(size=4) + 1j * np.random.default_rng(8).normal(size=4)
        w -= (v.conj() @ w) * v + (jv.conj() @ w) * jv; w /= np.linalg.norm(w); jw = Om @ w.conj()
        for sg in (1, -1):
            g = np.column_stack([v, w, sg * jv, sg * jw])
            if np.abs(g.T @ Om @ g - Om).max() < 1e-10 and np.abs(g.conj().T @ g - np.eye(4)).max() < 1e-10: return g
    raise RuntimeError("no Sp(2) frame")
def cp3_part(rng):
    S = build()["CP3"]; out = dict(link="CP^3"); out.update(ricci_check(S)); Om = S.Om4
    X = 1j * np.diag([1, 1, -1, -1]) / 2                                  # exp(2 pi X) = -1 central: effective period 2 pi
    out["X_in_sp2"] = float(np.abs(X.T @ Om + Om @ X).max())
    out["exp_2piX_is_central_minus1"] = float(np.abs(expm(2 * np.pi * X) + np.eye(4)).max())
    comps = []
    for v in (np.array([1, 0, 0, 0], complex), np.array([0, 0, 1, 0], complex)):
        g = sp2_with_col1(S, v); k, Y = kvec(S, g, X); wa, ws = weights(S, Y)
        comps.append(dict(K_norm=float(np.linalg.norm(k)), abs_weights=wa, signed_weights_J=ws, exponent_range=near_exponent(S, g, X, rng)))
    out["fixed_components"] = comps
    # fixed set count: zeros of |K|^2 over random points of CP^3 by local minimisation over S^7
    from scipy.optimize import minimize
    def K2(x):
        v = x[:4] + 1j * x[4:]; g = sp2_with_col1(S, v); k, _ = kvec(S, g, X); return k @ k
    labs = set(); vals = []
    for _ in range(12):
        x0 = rng.normal(size=8); res = minimize(K2, x0, method="BFGS", options=dict(gtol=1e-10)); v = res.x[:4] + 1j * res.x[4:]; v /= np.linalg.norm(v)
        if res.fun < 1e-10: labs.add(int(np.linalg.norm(v[:2]) > 0.5))
        vals.append(res.fun)
    out["n_fixed_components_found"] = len(labs); out["min_K2_found"] = float(min(vals))
    out["residual_symmetry_dim"] = centralizer_dim(S, X) - 1
    # |K|^2 on the 2D orbit space (t = |a|^2, s = |a^T b|), v = (a, b)
    grid = []
    for t in np.linspace(0.05, 0.95, 7):
        for f in (0.0, 0.5, 1.0):
            s = f * math.sqrt(t * (1 - t)); b1 = s / math.sqrt(t); b2 = math.sqrt(max(1 - t - b1 * b1, 0))
            g = sp2_with_col1(S, np.array([math.sqrt(t), 0, b1, b2], complex)); k, _ = kvec(S, g, X); grid.append((round(t, 3), f, float(k @ k)))
    out["K2_orbit_samples"] = grid
    out["K2_closed_form_maxdev"] = float(max(abs(K - (2 * t * (1 - t) - f * f * t * (1 - t))) for t, f, K in grid))   # |K|^2 = 2t(1-t) - s^2
    return out, S
def run(seed=119):
    rng = np.random.default_rng(seed); F, _ = flag_part(rng); C, _ = cp3_part(rng); return dict(F3=F, CP3=C)
if __name__ == "__main__":
    import json; print(json.dumps(run(), indent=1))
