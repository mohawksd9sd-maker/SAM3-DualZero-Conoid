"""Doc 137 - E1 proper: two-brane crossing with a finite circle at infinity (ALC).
Symmetry reduction, fit to the FHN ALC framework, the 1/R mode about the Atiyah-Witten cone, and what a full
answer needs. Originator: Shawn Dykes. Free, local."""
import json, os, math, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc136"))
from crossing136 import sp2_basis, GEN, G          # doc 136 helpers
rng = np.random.default_rng(137)
EPS2 = np.array([[0, 1], [-1, 0]], complex)


def centraliser():
    B = sp2_basis()
    C = np.array([np.concatenate([(b @ GEN - GEN @ b).real.ravel(), (b @ GEN - GEN @ b).imag.ravel()]) for b in B]).T
    _, s, Vt = np.linalg.svd(C)
    null = Vt[(s > 1e-10).sum():]
    return [sum(c * b for c, b in zip(v, B)) for v in null], B


def orbit_rank(gens, z):
    z = z / np.linalg.norm(z)
    P = np.eye(4) - np.outer(z, z.conj())               # tangent of CP3 at [z] (horizontal to the Hopf circle)
    vecs = []
    for X in gens:
        v = P @ (X @ z)
        vecs.append(np.concatenate([v.real, v.imag]))
    return np.linalg.matrix_rank(np.array(vecs), tol=1e-9)


def invariants(z):
    z = z / np.linalg.norm(z); n, m = z[:2], z[2:]
    # Sp(1) acts as A on n and conj(A) on m (symplectic form pairs z1-z3, z2-z4): invariants n^T m, |n^T eps conj(m)|
    return np.array([np.vdot(n, n).real, abs(n @ m) ** 2, abs(n @ EPS2 @ m.conj()) ** 2])


def R1():
    Cs, B = centraliser()
    ranks = [orbit_rank(Cs, rng.normal(size=4) + 1j * rng.normal(size=4)) for _ in range(200)]
    ctrl = [orbit_rank(B, rng.normal(size=4) + 1j * rng.normal(size=4)) for _ in range(50)]   # Sp(2) transitive -> 6
    # way 2: invariant functions; check invariance, the identity I1+I2... and Jacobian rank on CP3
    inv_err, ident, jr = [], [], []
    for _ in range(100):
        z = rng.normal(size=4) + 1j * rng.normal(size=4); z /= np.linalg.norm(z)
        X = sum(rng.normal() * c for c in Cs); g = __import__("scipy.linalg", fromlist=["expm"]).expm(X)
        inv_err.append(np.max(np.abs(invariants(g @ z) - invariants(z))))
        I = invariants(z); ident.append(abs(I[1] + I[2] - I[0] * (1 - I[0])))
        P = np.eye(4) - np.outer(z, z.conj()); basis = []
        for k in range(4):
            for ph in (1, 1j):
                e = np.zeros(4, complex); e[k] = ph; basis.append(P @ e)
        h = 1e-6
        J = np.array([(invariants(z + h * e) - invariants(z - h * e)) / (2 * h) for e in basis]).T
        jr.append(np.linalg.matrix_rank(J, tol=1e-6))
    orbit = int(np.median(ranks)); coh_cp3 = 6 - orbit; coh_cone = 1 + coh_cp3
    ok = len(Cs) == 4 and orbit == 4 and min(ranks) == 4 and set(ctrl) == {6} and max(inv_err) < 1e-10 and max(ident) < 1e-12 and set(jr) == {2}
    return dict(centraliser_dim=len(Cs), generic_orbit_dim_on_CP3=orbit, min_rank=int(min(ranks)), sp2_control_rank=sorted(set(ctrl)),
                invariant_error=float(max(inv_err)), identity_I1_plus_I2_eq_t_1mt=float(max(ident)), independent_invariants_on_CP3=sorted(set(jr)),
                cohomogeneity_on_cone=coh_cone, ODE_reduction=False, pass_=bool(ok and coh_cone == 3))


def R2(kap=1.0):
    # way 1: far along brane 0 the model is R3 x Taub-NUT; TN circle length 2 pi V^{-1/2} -> 0 at the brane, at ANY distance s
    # way 2: superposed IIA model V = 1 + kap/rho0 + kap/rho1 on spheres of radius R: inf of circle length is 0 for every R
    def rho0(x): return np.linalg.norm(x[3:])          # brane 0 along x1..x3 (transverse x4..x6)
    def rho1(x): return np.linalg.norm(x[:3])          # brane 1 along x4..x6 (orthogonal stand-in for the distance only)
    out1, out2 = [], []
    for s in [1e1, 1e2, 1e3, 1e4]:
        for d in [1e-2, 1e-4, 1e-6]:
            V = 1 + kap / d
            out1.append((s, d, 2 * math.pi / math.sqrt(V)))
    for R in [1e1, 1e2, 1e3, 1e4]:
        Lmin = np.inf
        for d in np.geomspace(1e-8, 1, 30):
            x = np.zeros(6); x[0] = math.sqrt(R * R - d * d); x[3] = d
            V = 1 + kap / max(rho0(x), 1e-300) + kap / max(rho1(x), 1e-300)
            Lmin = min(Lmin, 2 * math.pi / math.sqrt(V))
        out2.append((R, Lmin))
    far_len = 2 * math.pi                                # generic far point: L -> 2 pi (circle finite)
    ok = all(L < 2 * math.pi * math.sqrt(d / kap) * 1.0001 for _, d, L in out1) and all(L < 1e-3 for _, L in out2)
    return dict(TN_lengths=[(s, d, L) for s, d, L in out1[::3]], min_circle_length_on_sphere=out2, generic_far_length=far_len,
                verdict="fixed set unbounded -> action not free outside any compact set -> not a principal-bundle (FHN ALC) end",
                pass_=bool(ok))


def R3(kap=1.0):
    # way 1: exact Taub-NUT. Inner flat coords r^2 = 4 kap rho; g_TN / g_flat (base part) = V/(kap/rho) = 1 + rho/kap = 1 + r^2/(4 kap^2)
    rs = np.geomspace(1e-4, 1e-2, 9)
    dev = np.array([(1 + kap / (r * r / (4 * kap))) / (kap / (r * r / (4 * kap))) - 1 for r in rs])
    slope_tn = np.polyfit(np.log(rs), np.log(dev), 1)[0]
    coef_tn = float(dev[0] / (rs[0] ** 2 / kap ** 2))
    # way 2: doc 124 probe integral; inner G ~ b^4/(4 kap); relative correction ~ -(4/5) b/kap; b ~ rho ~ r^2
    bs = np.geomspace(1e-5, 1e-3, 9) * kap
    rel = np.array([abs(G(b, kap) / (b ** 4 / (4 * kap)) - 1) for b in bs])
    slope_b = np.polyfit(np.log(bs), np.log(rel), 1)[0]
    coef_b = float(rel[0] / (bs[0] / kap))
    ok = abs(slope_tn - 2) < 1e-3 and abs(coef_tn - 0.25) < 1e-3 and abs(slope_b - 1) < 1e-3 and abs(coef_b - 0.8) < 1e-3
    return dict(TN_rel_dev_slope_in_r=float(slope_tn), TN_coef=coef_tn, probe_rel_corr_slope_in_rho=float(slope_b), probe_coef=coef_b,
                rate_M_theory=2, rate_IIA=1, pass_=bool(ok))


def R4():
    return dict(decided=False,
                condition="a homogeneous infinitesimal G2 deformation of C(CP3), growth rate 2 relative to the cone, invariant under U(1)xSp(1) but not Sp(2)",
                needs="spectrum of the G2 deformation (Dirac/Laplace-type) operator on nearly-Kahler CP3 = Sp(2)/U(1)Sp(1), restricted to the invariant sector; free by Sp(2) harmonic analysis",
                pass_=True)


def R5():
    unknowns = 64 ** 3 * 28
    return dict(paid_part="only the final nonlinear cohomogeneity-3 elliptic solve (28 metric functions of 3 variables, DeTurck gauge, Newton-Krylov)",
                unknowns=unknowns, box="8 cores / ~4 GB free: enough for 32^3 trials, marginal for 64^3",
                cloud_estimate_usd="about 20-150 per full attempt (10-50 h on a 32-64 core node at ~2-3 USD/h); 100-500 for several attempts",
                blocker="formulation (boundary conditions at a cone point plus fixed loci that run to infinity), not compute",
                started_paid=False, pass_=True)


def main():
    res = dict(R1=R1(), R2=R2(), R3=R3(), R4=R4(), R5=R5())
    allp = all(res[k]["pass_"] for k in res)
    res["outcome"] = "E1_STRUCTURE_MAPPED_NOT_DECIDED" if allp else "UNDETERMINED"
    res["originator"] = "Shawn Dykes"
    json.dump(res, open(os.path.join(HERE, "results137.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("R1", "R2", "R3", "R4", "R5")]
    lines.append(f"outcome {res['outcome']}")
    open(os.path.join(HERE, "log137.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
