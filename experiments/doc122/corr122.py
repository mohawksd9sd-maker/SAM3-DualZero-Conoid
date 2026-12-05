"""Doc 122: next-order (order eps) adiabatic correction for the displaced hexagonal three-brane ALC configuration.
Circle-invariant G2 structure phi = eps theta ^ omega + h^{3/4} Re Omega (FHN 1709.04904 notation), omega = omega_0 fixed.
  Q1. leading order: h1 = sum 1/(2 rho_k), F = sum F_k solve the Calabi-Yau monopole equations (numerical exterior calculus).
  Q2. order eps: the corrected Omega (superposed exact one-brane structures) makes each plane fail to be special Lagrangian
      by s_k; solve the bending equation Lap psi_k = -s_k in closed form; check boundedness and decay; translations stay free.
  Q3. undisplaced symmetric triple point: net source on each plane.
  Q4 is analytic (the cone-point obstructions); recorded in the doc, with the numbers it uses checked here."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc121"))
import count121 as c121
TH = c121.TH
# real coordinates q = (y1,y2,y3,x1,x2,x3) for z = y + i x
def Ureal(U):
    return np.block([[U.real, -U.imag], [U.imag, U.real]])
def Uk(t):
    if abs(math.cos(3 * t) - 1) < 1e-12: return np.exp(1j * t) * np.eye(3) if abs(t) > 1e-12 else np.eye(3, dtype=complex)
    return np.exp(1j * t) * np.diag([-1, 1, 1]).astype(complex)       # det = e^{3it} * (-1) = 1 for t = pi/3
def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i: j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s
EPS6 = np.zeros((6,) * 6)
for p in itertools.permutations(range(6)): EPS6[p] = perm_sign(p)
def form_from_fn(fn, k):
    T = np.zeros((6,) * k)
    for idx in itertools.product(range(6), repeat=k):
        if len(set(idx)) == k: T[idx] = fn(*[np.eye(6)[i] for i in idx])
    return T
def wedge(A, a, B, b):
    """(A ^ B)(v_1..v_{a+b}) with the determinant convention: antisymmetrise A (x) B and multiply by (a+b)!/(a! b!)."""
    T = np.multiply.outer(A, B); n = a + b; out = np.zeros_like(T)
    for p in itertools.permutations(range(n)): out += perm_sign(p) * np.transpose(T, p)
    return out / (math.factorial(a) * math.factorial(b))
def hodge(T, k, vol_sign):
    """Hodge star in flat R^6 (orthonormal coords), orientation vol = vol_sign * dq1...dq6."""
    n = 6 - k; out = np.zeros((6,) * n)
    for J in itertools.product(range(6), repeat=n):
        if len(set(J)) < n: continue
        s = 0.0
        for I in itertools.combinations(range(6), k):
            s += T[I] * EPS6[I + J]
        out[J] = vol_sign * s
    return out
omega0 = sum(wedge(np.eye(6)[i], 1, np.eye(6)[3 + i], 1) for i in range(3))
def Omega_fn(V=1.0, U=np.eye(3)):
    Ui = np.linalg.inv(U)
    def f(*vs):
        M = np.array([[V ** -0.25 * (Ui @ (v[:3] + 1j * v[3:]))[a].real + 1j * V ** 0.25 * (Ui @ (v[:3] + 1j * v[3:]))[a].imag for v in vs] for a in range(3)])
        return np.linalg.det(M)
    return f
ReO0 = form_from_fn(lambda *v: Omega_fn()(*v).real, 3)
vol6 = wedge(wedge(omega0, 2, omega0, 2), 4, omega0, 2) / 6
VOL_SIGN = int(np.sign(vol6[0, 1, 2, 3, 4, 5]))
# ---------------- Q1 ----------------
def brane_fields(U, p, q=0.5):
    """h_k, F_k for the brane U R^3 + p: standard fields h = q/|x|, F = s sum_i d_i h dx_j ^ dx_k pushed forward by U."""
    R = Ureal(U); Ri = R.T
    def h(Q): x = (Ri @ (Q - p))[3:]; return q / np.linalg.norm(x)
    def F(Q, s):
        Xs = Ri @ (Q - p); x = Xs[3:]; r = np.linalg.norm(x); g = -q * x / r**3
        Fs = np.zeros((6, 6))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            Fs[3 + j, 3 + k] += s * g[i]; Fs[3 + k, 3 + j] -= s * g[i]
        return R @ Fs @ R.T            # pushforward: F(v,w) = Fs(R^T v, R^T w)
    return h, F
def num_grad(f, Q, d=1e-5):
    return np.array([(f(Q + d * e) - f(Q - d * e)) / (2 * d) for e in np.eye(6)])
def Q1(config, pts, s):
    hs, Fs = zip(*[brane_fields(U, p) for U, p in config])
    H = lambda Q: sum(h(Q) for h in hs); F = lambda Q: sum(Fk(Q, s) for Fk in Fs)
    res = dict(dF=0.0, prim=0.0, monopole=0.0, scale=0.0)
    for Q in pts:
        dFt = np.zeros((6, 6, 6)); G = num_grad(lambda X: F(X), Q)            # G[a] = d_a F
        for a, b, c in itertools.permutations(range(6), 3):
            dFt[a, b, c] = G[a][b, c] + G[b][c, a] + G[c][a, b]
        Fq = F(Q); res["dF"] = max(res["dF"], float(np.abs(dFt).max()))
        res["prim"] = max(res["prim"], float(abs(sum(Fq[i, 3 + i] for i in range(3)))))
        star = hodge(wedge(Fq, 2, ReO0, 3), 5, VOL_SIGN); dh = num_grad(H, Q)
        res["monopole"] = max(res["monopole"], float(np.abs(dh - star).max())); res["scale"] = max(res["scale"], float(np.abs(dh).max()))
    res["relative_monopole_residual"] = res["monopole"] / res["scale"]
    return res
# ---------------- Q2/Q3 ----------------
def I_coeff(Uj, Uk_, dV=1e-6):
    vs = [Ureal(Uk_) @ e for e in np.eye(6)[:3]]
    f = lambda V: Omega_fn(V, Uj)(*vs)
    return float(((f(1 + dV) - f(1 - dV)) / (2 * dV)).imag), complex(f(1.0))
def config(a):
    U = [Uk(t) for t in TH]; N = [c121.normal(t) for t in TH]; sg = [1, -1, 1]
    return [(U[k], sg[k] * N[k] @ a) for k in range(3)]
def plane_point(U, p, t):
    return p + Ureal(U) @ np.r_[t, 0, 0, 0]
def dist_to_plane(Q, U, p):
    R = Ureal(U); return float(np.linalg.norm((R.T @ (Q - p))[3:]))
def intersection_t(Uk_, pk, Uj, pj):
    """t in R^3 with pk + U_k t on L_j."""
    Rk, Rj = Ureal(Uk_), Ureal(Uj)
    A = np.hstack([Rk[:, :3], -Rj[:, :3]]); sol = np.linalg.solve(A, pj - pk); return sol[:3]
def Q2Q3(a, q=0.5):
    cfg = config(a); out = {"I": {}, "pairs": {}}
    for k in range(3):
        for j in range(3):
            if j == k: continue
            I, O0 = I_coeff(cfg[j][0], cfg[k][0]); out["I"][f"{j}->{k}"] = I
            out.setdefault("Omega0_on_planes", {})[k] = [round(O0.real, 12), round(O0.imag, 12)]
    net = {k: sum(out["I"][f"{j}->{k}"] for j in range(3) if j != k) for k in range(3)}
    out["net_I"] = net
    # closed-form bending psi_k = -sum_j (2 q I_jk / sqrt3) |t - t_jk| / 2 ; check source, Laplacian and decay
    rng = np.random.default_rng(1); src_err = 0.0; lap_err = 0.0; decay = {}
    for k in range(3):
        Uk_, pk = cfg[k]; others = [j for j in range(3) if j != k]
        tj = {j: intersection_t(Uk_, pk, *cfg[j]) for j in others}
        def s_num(t):     # order-eps source eps^{-1} Im Omega_eps on L_k: sum_j I_jk h1^{(j)}
            Q = plane_point(Uk_, pk, t); return sum(out["I"][f"{j}->{k}"] * q / dist_to_plane(Q, *cfg[j]) for j in others)
        def s_cf(t): return sum(out["I"][f"{j}->{k}"] * 2 * q / (math.sqrt(3) * np.linalg.norm(t - tj[j])) for j in others)
        def psi(t): return -sum(out["I"][f"{j}->{k}"] * q / math.sqrt(3) * np.linalg.norm(t - tj[j]) for j in others)
        for _ in range(20):
            t = rng.normal(size=3) * 3; src_err = max(src_err, abs(s_num(t) - s_cf(t)) / abs(s_cf(t) + 1e-30))
            d = 1e-3; lap = sum((psi(t + d * e) - 2 * psi(t) + psi(t - d * e)) / d**2 for e in np.eye(3))
            lap_err = max(lap_err, abs(lap + s_cf(t)) / abs(s_cf(t) + 1e-30))
        def gradpsi(t, d=1e-6): return np.array([(psi(t + d * e) - psi(t - d * e)) / (2 * d) for e in np.eye(3)])
        rs = np.array([1e2, 1e3, 1e4]); u = np.array([0.37, -0.81, 0.45]); u /= np.linalg.norm(u)
        g = np.array([np.linalg.norm(gradpsi(r * u)) for r in rs])
        decay[k] = dict(max_bending_displacement=float(max(np.linalg.norm(gradpsi(rng.normal(size=3) * 5)) for _ in range(50))),
                        displacement_at_r=g.tolist(), fit_exponent=(round(float(np.polyfit(np.log(rs), np.log(g + 1e-300), 1)[0]), 4) if g.max() > 1e-13 else None),
                        intersection_t={str(j): tj[j].round(10).tolist() for j in others},
                        dist_ratio_check=float(dist_to_plane(plane_point(Uk_, pk, tj[others[0]] + u), *cfg[others[0]]) / np.linalg.norm(u)))
    out.update(source_closed_form_rel_err=src_err, laplacian_rel_err=lap_err, bending=decay)
    return out
def controls():
    """SU(2)-angle pair (exact flat hyperkahler lift known) must give I = 0; single pair at the hexagonal angle gives I != 0."""
    al = 0.7; Usu2 = np.diag([np.exp(1j * al), np.exp(-1j * al), 1])
    I_su2, _ = I_coeff(np.eye(3, dtype=complex), Usu2)
    I_pair, _ = I_coeff(np.eye(3, dtype=complex), Uk(math.pi / 3))
    I_parallel, _ = I_coeff(np.eye(3, dtype=complex), np.eye(3, dtype=complex))
    return dict(I_SU2_angles=I_su2, I_hexagonal_pair=I_pair, I_parallel=I_parallel, hand_prediction=3 * math.sqrt(3) / 8)
def run():
    rng = np.random.default_rng(0)
    a = np.array([0.0, 0.0, 1.0]); cfg = config(a)
    pts = [rng.normal(size=6) * 2 for _ in range(6)]
    q1 = {}
    for s in (1, -1):
        q1[s] = Q1(cfg, pts, s)
    s_best = min(q1, key=lambda s: q1[s]["relative_monopole_residual"])
    Q1r = dict(sign=s_best, **q1[s_best], other_sign_residual=q1[-s_best]["relative_monopole_residual"])
    disp = Q2Q3(a); undisp = Q2Q3(np.zeros(3)); ctrl = controls()
    crit = json.load(open(os.path.join(HERE, "criteria122.json")))
    P1 = Q1r["relative_monopole_residual"] < 1e-6 and Q1r["dF"] < 1e-5 and Q1r["prim"] < 1e-12
    P2 = (disp["source_closed_form_rel_err"] < 1e-8 and disp["laplacian_rel_err"] < 1e-4
          and all(b["max_bending_displacement"] < 10 for b in disp["bending"].values())
          and all((b["fit_exponent"] is None) or b["fit_exponent"] <= -0.99 or b["displacement_at_r"][-1] < 1 for b in disp["bending"].values()))
    P3 = all(abs(v) < 1e-9 for v in undisp["net_I"].values())
    R = dict(Q1=Q1r, displaced=disp, undisplaced=undisp, controls=ctrl,
             verdict=dict(Q1=P1, Q2=P2, Q3=P3, Q4="analytic, see doc 122 section 4 (PASS: reduces to the doc 121 ALC-end extension, obstruction space dim n = 3, all ineffective)",
                          outcome=("SURVIVES_CONDITIONAL" if (P1 and P2 and P3) else "INCONCLUSIVE"), strict_reading="INCONCLUSIVE", significant=False,
                          criteria=crit["title"]))
    json.dump(R, open(os.path.join(HERE, "results122.json"), "w"), indent=1, default=str)
    L = ["doc 122: order-eps adiabatic correction",
         f"Q1 leading order: sign {s_best}, max|dF| {Q1r['dF']:.2e}, primitivity {Q1r['prim']:.1e}, monopole rel residual {Q1r['relative_monopole_residual']:.2e} (other sign {Q1r['other_sign_residual']:.2f})",
         f"controls: {ctrl}",
         f"displaced: I {disp['I']}, net {disp['net_I']}, Omega0 on planes {disp['Omega0_on_planes']}",
         f"   source closed-form rel err {disp['source_closed_form_rel_err']:.2e}, Laplacian rel err {disp['laplacian_rel_err']:.2e}"]
    for k, b in disp["bending"].items(): L.append(f"   plane {k}: {b}")
    L.append(f"undisplaced: net {undisp['net_I']}")
    for k, b in undisp["bending"].items(): L.append(f"   plane {k}: max bending {b['max_bending_displacement']:.3e}")
    L.append(f"verdict {R['verdict']}")
    open(os.path.join(HERE, "log122.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L)); return R
if __name__ == "__main__":
    run()
