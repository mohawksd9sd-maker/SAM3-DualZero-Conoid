"""Doc 124: the two-brane core at finite circle size. Originator: Shawn Dykes.
R1 symmetry reduction, F1 far-field matching (sympy), E1 existence status. Free, under 2 s."""
import json, os
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(124)


def so3_gens():
    G = []
    for (i, j) in [(1, 2), (2, 0), (0, 1)]:
        g = np.zeros((3, 3)); g[i, j] = -1; g[j, i] = 1; G.append(g)
    return G


def orbit_dim(x, y):
    """SO(3) acting diagonally on C^3 = R^3 (x) + i R^3 (y)."""
    vecs = [np.r_[g @ x, g @ y] for g in so3_gens()]
    return int(np.linalg.matrix_rank(np.array(vecs), tol=1e-10))


def R1():
    x, y = rng.normal(size=3), rng.normal(size=3)
    generic = orbit_dim(x, y)
    on_L0 = orbit_dim(x, 0 * y)                    # brane L0: y = 0
    w = np.exp(2j * np.pi / 3) * x                 # brane L1 = e^{2 pi i/3} R^3
    on_L1 = orbit_dim(w.real, w.imag)
    origin = orbit_dim(0 * x, 0 * y)
    # invariance of L1 under SO(3): g(e^{i a} x) = e^{i a}(g x)
    total_generic = generic + 1                     # plus the M-theory circle (free off the branes)
    cohom = 7 - total_generic
    return dict(SO3_orbit_dim_generic=generic, on_L0=on_L0, on_L1=on_L1, at_origin=origin,
                generic_orbit_dim_with_circle=total_generic, cohomogeneity_7d=cohom,
                IIA_base_quotient_dim=6 - generic, IIA_invariants=["|x|^2", "|y|^2", "x.y"],
                symmetry="SO(3)_diag x U(1)_circle (centralizer of the circle in Sp(2) for C(CP3) is U(1) x Sp(1))",
                ODE_reduction=bool(cohom == 1),
                pass_=bool(generic == 3 and on_L0 == 2 and on_L1 == 2 and cohom == 3))


def I_from_doc122():
    p = os.path.join(HERE, "..", "doc122", "results122.json")
    try:
        r = json.load(open(p))
        def walk(o):
            if isinstance(o, dict):
                for k, v in o.items():
                    if "hex" in str(k).lower() and isinstance(v, (int, float)):
                        return float(v)
                    w = walk(v)
                    if w is not None: return w
            return None
        return walk(r)
    except Exception:
        return None


def F1():
    t, I, q = sp.symbols("t I q", positive=True)
    psi = sp.Function("psi")
    # distance from a point of L0 at radius t to L1 is (sqrt3/2) t (doc 122); partner field h = q/dist
    s = I * q / (sp.sqrt(3) / 2 * t)
    ode = sp.Eq(psi(t).diff(t, 2) + 2 / t * psi(t).diff(t), -s)   # SO(3)-invariant Laplacian on R^3
    sol = sp.dsolve(ode).rhs
    lin = sp.simplify(sp.diff(sol, t, 2).subs(t, 10**6) * 0 + sp.limit(sol / t, t, sp.oo))
    c = sp.simplify(-lin)
    I_val = sp.Rational(3, 8) * sp.sqrt(3)
    c_num = sp.nsimplify(c.subs({I: I_val, q: sp.Rational(1, 2)}))
    I_num_122 = I_from_doc122()
    free = sorted(str(f) for f in sol.free_symbols if str(f).startswith("C"))
    # residual check of the general solution
    resid = sp.simplify(ode.lhs.subs(psi(t), sol).doit() - ode.rhs)
    return dict(general_solution=str(sol), kink_coefficient=str(c), c_value=str(c_num),
                c_float=float(c_num), target=3 / 16, I_hex_from_doc122=I_num_122,
                I_exact=float(I_val), integration_constants=free, ode_residual=str(resid),
                core_can_change="only the constant A and the decaying B/|t| term (SO(3) forbids translations)",
                note="the 3/16 kink is fixed by the far-field source alone; any core with this symmetry reproduces it",
                pass_=bool(abs(float(c_num) - 3 / 16) < 1e-12 and resid == 0 and len(free) == 2
                           and (I_num_122 is None or abs(I_num_122 - float(I_val)) < 1e-9)))


def E1():
    return dict(status="not decided",
                reason=("nonlinear G2 equations of cohomogeneity 3 (R1), with the circle collapsing on two "
                        "intersecting 3-planes and a C(CP3) cone point at the centre; no known ansatz reduces it "
                        "to ODEs. The only known CS-ALC G2 example (FHN26 Ex. 10.5) has a C(S3xS3) point. "
                        "A construction would need an iterative nonlinear 3D solve (Newton on a cohomogeneity-3 "
                        "grid with singular boundary conditions), which is the long hunt the budget rule excludes."),
                core_scale="epsilon * q (where the single-brane correction eps*h1 = eps*q/rho reaches 1)",
                pass_=False)


def run():
    res = dict(R1=R1(), F1=F1(), E1=E1())
    res["outcome"] = "INCONCLUSIVE" if (res["R1"]["pass_"] and res["F1"]["pass_"] and not res["E1"]["pass_"]) else "CHECK"
    res["significant"] = False
    with open(os.path.join(HERE, "results124.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    lines = ["doc 124 results (originator: Shawn Dykes)",
             f"R1 pass={res['R1']['pass_']}: SO(3) orbit dim generic {res['R1']['SO3_orbit_dim_generic']}, on branes {res['R1']['on_L0']}/{res['R1']['on_L1']}, cohomogeneity {res['R1']['cohomogeneity_7d']} (ODE reduction: {res['R1']['ODE_reduction']})",
             f"F1 pass={res['F1']['pass_']}: psi = {res['F1']['general_solution']}; kink c = {res['F1']['kink_coefficient']} = {res['F1']['c_value']} (target 3/16); I from doc 122 {res['F1']['I_hex_from_doc122']}",
             f"E1: {res['E1']['status']}",
             f"outcome {res['outcome']}; significant False"]
    open(os.path.join(HERE, "log124.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    run()
