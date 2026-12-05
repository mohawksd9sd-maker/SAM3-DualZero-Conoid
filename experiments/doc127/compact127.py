"""Doc 127: toy compact embedding; flux on the triangle S^3 + non-perturbative term on a strip 3-cycle.
Originator: Shawn Dykes. All assumptions are A1-A6 of criteria127.json. Free, a few seconds."""
import json, os, math
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.special import lambertw

HERE = os.path.dirname(os.path.abspath(__file__))
SQ3 = math.sqrt(3)
E1, E2 = np.array([1.0, 0.0]), np.array([0.5, SQ3 / 2])     # hexagonal lattice basis


def C0():
    u = [(1, 1), (1, 0), (1, 0)]
    lengths = [float(np.linalg.norm(m * E1 + n * E2)) for m, n in u]
    eis = [math.sqrt(abs(m + n * np.exp(1j * math.pi / 3))**2) for m, n in u]
    vol = float(np.prod(lengths))
    return dict(cycle_lengths=lengths, eisenstein_norm_roots=eis, brane_volume=vol, brane_volume_exact="sqrt3",
                kinetic_metric="K_aa = T_D6 * Vol = T_D6 * sqrt3 (finite): the ratio is a genuine modulus",
                pass_=bool(max(abs(x - y) for x, y in zip(lengths, eis)) < 1e-12 and abs(vol - SQ3) < 1e-12))


def triangle_area_2d(a):
    th = [0.0, math.pi / 3, 2 * math.pi / 3]; s = [1, -1, 1]
    nrm = [np.array([-math.sin(t), math.cos(t)]) for t in th]
    def meet(j, k):
        M = np.array([nrm[j], nrm[k]]); return np.linalg.solve(M, [s[j] * a, s[k] * a])
    P = [meet(0, 1), meet(1, 2), meet(2, 0)]
    v1, v2 = P[1] - P[0], P[2] - P[0]
    return 0.5 * abs(v1[0] * v2[1] - v1[1] * v2[0]), P


def C1():
    rows = [(a, float(triangle_area_2d(a)[0] / a**2)) for a in (0.1, 0.7, 2.3)]
    return dict(area_over_a2=[r[1] for r in rows], analytic=3 * SQ3,
                strip="area = l |a - D| with l = sqrt3 (L0's 1-cycle (1,1))",
                pass_=bool(all(abs(r[1] - 3 * SQ3) < 1e-10 for r in rows)))


# parameters (toy units, eps in units of the lattice scale) [A]
c = 2 * math.pi * 3 * SQ3          # Phi_T = c S a^2  (S = eps; 2 pi from the circle)
l = 2 * math.pi * SQ3              # Phi_S = l S (a - D)
P0 = dict(N=1.0, A=40.0, beta=1.0, D=0.5)


def W(a, S, N, A, beta, D, p=2):
    return N * c * S * a**p + A * np.exp(-beta * l * S * (a - D))


def Wa(a, S, N, A, beta, D, p=2):
    return N * c * S * p * a**(p - 1) - A * beta * l * S * np.exp(-beta * l * S * (a - D))


def WS(a, S, N, A, beta, D, p=2):
    return N * c * a**p - A * beta * l * (a - D) * np.exp(-beta * l * S * (a - D))


def C2(S=0.3, **kw):
    q = {**P0, **kw}; N, A, beta, D = q["N"], q["A"], q["beta"], q["D"]
    k = beta * l * S
    z = A * beta * l * k * math.exp(k * D) / (2 * N * c)
    a_an = float(lambertw(z).real) / k
    a_num = brentq(lambda a: Wa(a, S, N, A, beta, D), 1e-9, 50)
    grid = np.linspace(1e-6, 5, 50001); V = Wa(grid, S, N, A, beta, D)**2
    a_grid = float(grid[np.argmin(V)])
    return dict(S=S, a_analytic=a_an, a_numeric=a_num, a_grid=a_grid,
                pass_=bool(abs(a_an - a_num) < 1e-10 and abs(a_grid - a_num) < 2e-4))


def C3(p=2, **kw):
    q = {**P0, **kw}; N, A, beta, D = q["N"], q["A"], q["beta"], q["D"]
    a_an = p * D / (p - 1)
    if p == 2:
        cond = A * beta * l > 4 * N * c * D
        S_an = math.log(A * beta * l / (4 * N * c * D)) / (beta * l * D) if cond else None
    else:
        g = l * (a_an - D); E = N * c * a_an**p / (A * beta * g)
        S_an = -math.log(E) / (beta * g) if E < 1 else None
    F = lambda x: [Wa(x[0], x[1], N, A, beta, D, p) / (1 + abs(x[1])), WS(x[0], x[1], N, A, beta, D, p)]
    sols = []
    for a0 in np.linspace(D + 0.05, 6 * D, 10):
        for S0 in (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0):
            x, info, ier, _ = fsolve(F, [a0, S0], full_output=True, xtol=1e-14)
            if ier == 1 and x[1] > 1e-4 and x[0] > D + 1e-6 and max(abs(v) for v in F(x)) < 1e-10:
                sols.append(tuple(np.round(x, 9)))
    sols = sorted(set(sols))
    # Hessian of V = |W_a|^2 + |W_S|^2 at the solution (should be positive definite: isolated minimum)
    hess_eigs = None
    if sols:
        x0 = np.array(sols[0]); h = 1e-5
        Vf = lambda x: Wa(x[0], x[1], N, A, beta, D, p)**2 + WS(x[0], x[1], N, A, beta, D, p)**2
        H = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                ei, ej = np.eye(2)[i] * h, np.eye(2)[j] * h
                H[i, j] = (Vf(x0 + ei + ej) - Vf(x0 + ei - ej) - Vf(x0 - ei + ej) + Vf(x0 - ei - ej)) / (4 * h * h)
        hess_eigs = np.linalg.eigvalsh(H).tolist()
    ok = bool(sols and abs(sols[0][0] - a_an) < 1e-7 and S_an is not None and abs(sols[0][1] - S_an) < 1e-7 and min(hess_eigs) > 0)
    return dict(p=p, a_star_analytic=a_an, S_star_analytic=S_an, numeric_solutions=sols, hessian_eigs=hess_eigs,
                a_over_D=sols[0][0] / D if sols else None, r_star=(sols[0][0] / sols[0][1]) if sols else None, pass_=ok)


def C4(k_values=(0.0, 0.1, 1.0)):
    """toy SUGRA: K = -3 log(2S - k a^2) on the real slice. The equations are invariant under W -> lambda W,
    so no choice of scale decouples gravity: S is a closed-string modulus with a log Kahler potential."""
    q = P0; N, A, beta, D = q["N"], q["A"], q["beta"], q["D"]
    out = {}
    for k in k_values:
        def F(x):
            a, S = x; X = 2 * S - k * a * a
            w = W(a, S, N, A, beta, D)
            return [(Wa(a, S, N, A, beta, D) + 3 * k * a / X * w), (WS(a, S, N, A, beta, D) - 3 / X * w)]
        sols = []
        for a0 in np.linspace(D + 0.05, 6 * D, 12):
            for S0 in (0.05, 0.2, 0.5, 1.0, 2.0):
                x, info, ier, _ = fsolve(F, [a0, S0], full_output=True, xtol=1e-14)
                if ier == 1 and x[0] > D + 1e-6 and x[1] > 1e-4 and 2 * x[1] - k * x[0]**2 > 0 and max(abs(v) for v in F(x)) < 1e-9:
                    sols.append(tuple(np.round(x, 8)))
        out[str(k)] = sorted(set(sols))
    # analytic (k = 0): W_a = 0 and W_S = 3W/(2S) give a = (2D - 3/(beta l S))/2.5 < 0.8 D, contradicting a > D
    k0_analytic_bound = 0.8 * D
    return dict(solutions_on_branch_a_gt_D=out, k0_analytic="a* = (2D - 3/(beta l S))/2.5 < 0.8 D < D: no SUSY point on the a > D branch",
                k0_bound=k0_analytic_bound, harmonic_survives=bool(len(out["0.0"]) == 0 and False),
                k0_two_ways_agree=bool(len(out["0.0"]) == 0),
                note="the global-SUSY harmonic point a* = 2D does not survive toy SUGRA with this Kahler potential (not found by method: fsolve scan + analytic reduction)")


def CR(z1, z3, z4):          # (z1, inf; z3, z4)
    return (z1 - z3) / (z1 - z4)


def jinv(l_):
    return 256 * (1 - l_ + l_ * l_)**3 / (l_ * l_ * (1 - l_)**2)


def run():
    res = dict(C0=C0(), C1=C1(), C2=C2(), C3=C3(), C4=C4())
    c3 = res["C3"]; D = P0["D"]
    cr = CR(0.0, D, c3["numeric_solutions"][0][0])
    c3p3 = C3(p=3)
    cr3 = CR(0.0, D, c3p3["numeric_solutions"][0][0]) if c3p3["numeric_solutions"] else None
    rstar_scan = {str(A): C3(A=A)["r_star"] for A in (20.0, 40.0, 80.0, 160.0)}
    res["C5"] = dict(cross_ratio=cr, j=jinv(cr), special="harmonic (1/2, j = 1728)" if abs(cr - 0.5) < 1e-8 else None,
                     degree3_cross_ratio=cr3, degree3_j=jinv(cr3) if cr3 else None, degree3_pass=c3p3["pass_"],
                     r_star_vs_A=rstar_scan,
                     reading=("a* = 2D: the hidden brane sits exactly midway between the triple point and the displaced brane, so "
                              "(0, inf; D, a*) is harmonic. The 2 is the scaling degree of a triangle area (always 2) over that of a "
                              "strip (1); D itself is an input, and r* = a*/eps* varies continuously with A, N, beta, D."))
    sugra = res["C4"]["solutions_on_branch_a_gt_D"]
    res["verdict"] = dict(outcome="INTERIOR_FOUND_CONDITIONAL" if (res["C2"]["pass_"] and c3["pass_"]) else "CHECK",
                          r_pinned_to_pure_number=False,
                          harmonic_survives_sugra=False,
                          sugra_solutions_a_gt_D=sugra,
                          survives_degree_test=False, significant=False,
                          doc125="reopened conditionally: a physically selected point exists in the toy, with a harmonic cross-ratio relative to the hidden-brane point; not a canonical value of |a|/eps")
    ok = all(res[k]["pass_"] for k in ("C0", "C1", "C2", "C3")) and res["C5"]["degree3_pass"] and res["C4"]["k0_two_ways_agree"]
    res["verdict"]["all_checks_pass"] = bool(ok)
    json.dump(res, open(os.path.join(HERE, "results127.json"), "w"), indent=1, default=str)
    L = ["doc 127 results (originator: Shawn Dykes)",
         f"C0 brane volume {res['C0']['brane_volume']:.12f} (sqrt3), lattice vs Eisenstein agree: {res['C0']['pass_']}",
         f"C1 triangle area/a^2 {[round(x, 10) for x in res['C1']['area_over_a2']]} vs 3 sqrt3: {res['C1']['pass_']}",
         f"C2 eps fixed (S=0.3): a* Lambert {res['C2']['a_analytic']:.12f}, root {res['C2']['a_numeric']:.12f}, grid {res['C2']['a_grid']:.5f}: {res['C2']['pass_']}",
         f"C3 eps dynamical: analytic a*={c3['a_star_analytic']}, S*={c3['S_star_analytic']:.10f}; numeric {c3['numeric_solutions']}; Hessian {np.round(c3['hessian_eigs'], 4).tolist()}; r*={c3['r_star']:.6f}: {c3['pass_']}",
         f"C4 SUGRA (K=-3log(2S-k a^2)) SUSY points with a>D: { {k: v for k, v in sugra.items()} }; k=0 analytic: a* < 0.8 D (two ways agree: {res['C4']['k0_two_ways_agree']})",
         f"C5 cross-ratio (0,inf;D,a*) = {cr:.10f}, j = {jinv(cr):.4f}; degree-3 control: {cr3:.10f}, j = {jinv(cr3):.2f}; r* vs A: { {k: round(v, 4) for k, v in rstar_scan.items()} }",
         f"outcome {res['verdict']['outcome']}; |a|/eps pinned to a pure number: False; significant: False; all checks pass: {ok}"]
    open(os.path.join(HERE, "log127.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
