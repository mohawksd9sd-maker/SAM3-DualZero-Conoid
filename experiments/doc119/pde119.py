"""Doc 119, part D: the 2D symmetry-reduced problem that actually exists (the tuned, SO(3)-symmetric triple point) and a
grid-refinement study.  Weak-coupling IIA model (labelled analogy/assumption): harmonic function V on R^6 sourced on the three
special Lagrangian planes e^{i theta_k} R^3, theta_k = 0, pi/3, 2 pi/3.  V is SO(3)-invariant and homogeneous of degree -1,
so V = R^{-1} g(a, b) with a = (|x|^2-|y|^2)/R^2, b = 2 x.y/R^2 on the unit disc a^2+b^2 <= 1 (the orbit space S^5/SO(3);
branes sit at three boundary points).  We derive the reduced operator symbolically from the R^6 Laplacian in the invariants
(P,Q,S) = (|x|^2, |y|^2, x.y), verify the exact superposition solves it, then solve the 2D Dirichlet problem by second-order
finite differences on N x N grids (N = 128, 256, 512) and measure residuals and error scaling."""
import math, time
import numpy as np, sympy as sp
import scipy.sparse as ss, scipy.sparse.linalg as sl
P, Q, S_, a, b = sp.symbols("P Q S a b", real=True)
G = sp.Function("g")
def apply_reduced(expr):
    """R^6 Laplacian of R^{-1} expr(a, b) evaluated at R = 1, from the invariants (P, Q, S)."""
    R2 = P + Q; F = R2 ** sp.Rational(-1, 2) * expr.subs({a: (P - Q) / R2, b: 2 * S_ / R2}, simultaneous=True)
    d = sp.diff
    # Laplacian of F(|x|^2,|y|^2,x.y) on R^3 x R^3: Delta_x F = 6F_P + 4P F_PP + 4S F_PS + Q F_SS, same for y (P<->Q)
    Lap = 6 * (d(F, P) + d(F, Q)) + 4 * P * d(F, P, 2) + 4 * Q * d(F, Q, 2) + 4 * S_ * (d(F, P, S_) + d(F, Q, S_)) + (P + Q) * d(F, S_, 2)
    return sp.simplify(Lap.subs({P: (1 + a) / 2, Q: (1 - a) / 2, S_: b / 2}, simultaneous=True))
def coefficients():
    """L g = aa g_aa + ab g_ab + bb g_bb + a_ g_a + b_ g_b + c g; read off from L on 1, a, b, a^2, ab, b^2."""
    L = {m: apply_reduced(m) for m in (sp.Integer(1), a, b, a**2, a * b, b**2)}
    c = L[1]; ca = sp.simplify(L[a] - c * a); cb = sp.simplify(L[b] - c * b)
    aa = sp.simplify((L[a**2] - c * a**2 - ca * 2 * a) / 2); bb = sp.simplify((L[b**2] - c * b**2 - cb * 2 * b) / 2)
    ab = sp.simplify(L[a * b] - c * a * b - ca * b - cb * a)
    co = dict(aa=aa, ab=ab, bb=bb, a=ca, b=cb, c=c)
    # independent check on a cubic and a non-polynomial test function
    for t in (a**3 * b - 2 * b**2 * a, sp.exp(a) * sp.cos(b)):
        lhs = apply_reduced(t); rhs = co["aa"] * d2(t, a, a) + co["ab"] * d2(t, a, b) + co["bb"] * d2(t, b, b) + co["a"] * sp.diff(t, a) + co["b"] * sp.diff(t, b) + co["c"] * t
        assert sp.simplify(lhs - rhs) == 0
    return co
def d2(t, x, y): return sp.diff(t, x, y)
def exact(A, B):
    out = 0
    for t in (0, math.pi / 3, 2 * math.pi / 3):
        out = out + 1 / (math.sqrt(2) * np.sqrt(1 - A * math.cos(2 * t) - B * math.sin(2 * t)))
    return out
def solve(N, co, rad=0.85, half=0.9):
    h = 2 * half / (N - 1); x = np.linspace(-half, half, N); A, B = np.meshgrid(x, x, indexing="ij")
    inside = (A ** 2 + B ** 2) < rad ** 2; assert half > rad + 2 * h; idx = -np.ones((N, N), int); idx[inside] = np.arange(inside.sum())
    f = {k: sp.lambdify((a, b), v, "numpy") for k, v in co.items()}
    c = {k: np.broadcast_to(f[k](A, B), A.shape).astype(float) for k in f}
    with np.errstate(invalid="ignore"): ue = exact(A, B)
    rows, cols, vals = [], [], []; rhs = np.zeros(inside.sum())
    I, J = np.nonzero(inside)
    st = {(0, 0): None}
    for i, j in zip(I, J):
        r = idx[i, j]
        w = {(1, 0): c["aa"][i, j] / h**2 + c["a"][i, j] / (2 * h), (-1, 0): c["aa"][i, j] / h**2 - c["a"][i, j] / (2 * h),
             (0, 1): c["bb"][i, j] / h**2 + c["b"][i, j] / (2 * h), (0, -1): c["bb"][i, j] / h**2 - c["b"][i, j] / (2 * h),
             (1, 1): c["ab"][i, j] / (4 * h * h), (-1, -1): c["ab"][i, j] / (4 * h * h),
             (1, -1): -c["ab"][i, j] / (4 * h * h), (-1, 1): -c["ab"][i, j] / (4 * h * h),
             (0, 0): -2 * c["aa"][i, j] / h**2 - 2 * c["bb"][i, j] / h**2 + c["c"][i, j]}
        for (di, dj), wv in w.items():
            ii, jj = i + di, j + dj
            if idx[ii, jj] >= 0: rows.append(r); cols.append(idx[ii, jj]); vals.append(wv)
            else: rhs[r] -= wv * ue[ii, jj]
    M = ss.csr_matrix((vals, (rows, cols)), shape=(inside.sum(),) * 2)
    t0 = time.time(); u = sl.spsolve(M.tocsc(), rhs); dt = time.time() - t0
    res = float(np.abs(M @ u - rhs).max() / max(np.abs(rhs).max(), 1)); err = float(np.abs(u - ue[inside]).max())
    trunc = float(np.abs(M @ ue[inside] - rhs).max())          # local truncation of the exact solution
    return dict(N=N, h=h, unknowns=int(inside.sum()), residual_rel=res, max_error=err, max_trunc=trunc, solve_s=round(dt, 2))
def run(Ns=(128, 256, 512)):
    co = coefficients()
    # verify the exact superposition solves the reduced equation (pointwise at random interior points)
    gex = sum(1 / (sp.sqrt(2) * sp.sqrt(1 - a * sp.cos(2 * t) - b * sp.sin(2 * t))) for t in (0, sp.pi / 3, 2 * sp.pi / 3))
    Lex = co["aa"] * sp.diff(gex, a, 2) + co["ab"] * sp.diff(gex, a, b) + co["bb"] * sp.diff(gex, b, 2) + co["a"] * sp.diff(gex, a) + co["b"] * sp.diff(gex, b) + co["c"] * gex
    fL = sp.lambdify((a, b), Lex, "numpy"); rng = np.random.default_rng(3); pts = rng.uniform(-0.6, 0.6, (50, 2))
    exact_resid = float(max(abs(fL(*p)) for p in pts))
    disc = sp.simplify(co["aa"] * co["bb"] - (co["ab"] / 2) ** 2)
    rows = [solve(N, co) for N in Ns]
    orders = [math.log(rows[i]["max_error"] / rows[i + 1]["max_error"]) / math.log(rows[i]["h"] / rows[i + 1]["h"]) for i in range(len(rows) - 1)]
    return dict(coefficients={k: str(v) for k, v in co.items()}, ellipticity_det=str(disc), exact_solution_residual=exact_resid,
                rows=rows, observed_orders=orders)
if __name__ == "__main__":
    import json; print(json.dumps(run(), indent=1))
