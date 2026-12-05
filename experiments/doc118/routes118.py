"""Doc 118: multi-route attack on the three-cone G2 shape.  Assembles:
 A. links118: CP^3, SU(3)/T^2, S^3xS^3 by one engine - b2, b3, KL rate-window obstructions (goodness).
 B. quot118: free finite quotients of the flag (route 1) and what survives on them.
 C. symmetry content of the flux lattices (the 'three different types' pattern) for each link.
 D. route 3: a toy type IIA intersecting-D6 configuration on T^6 with three U(1) stacks, I_ab = I_bc = I_ca = 3, all
    intersections at triple points (Acharya-Witten: triple point of three D6 <-> cone over SU(3)/U(1)^2).
 E. route 6: Joyce-Karigiannis zero-count parity, and compute-cost estimates for routes 4-5.
Writes results_routes118.json and log_routes118.txt."""
import itertools, json, math, os, sys
import numpy as np
from scipy.optimize import fsolve
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
LOG = []; R = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
# ---------------- A ----------------
import links118
resA, SP = links118.run()
say("== A. homogeneous nearly-Kahler links ==")
for k, v in resA.items():
    say(f"{v['name']:10s} NK checks {{scale {v['nk']['scale']:.6f}, |dImO+2om^2| {v['nk']['dIm_plus_2om2']:.1e}, |ReO|^2 {v['nk']['ReO_norm2']:.6f}}}"
        f"  b2={v['b2']} b3={v['b3']}  gamma(mu=12)={v['gamma_mu12_complexdim']}  gamma(0<mu<12)={v['gamma_mu_in_0_12']}")
    say("     rates in (-3,0] (rep, mu, lam, dim, gamma-dim):", v["window"])
    cas = sorted({(r["rep"], r["casimir"]) for r in v["rows"]}, key=lambda x: x[1])
    say("     irreps scanned with Hom_K(V, Lambda^2) != 0 (rep, Casimir):", cas)
R["A"] = {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in resA.items()}
R["A_rows"] = {k: v["rows"] for k, v in resA.items()}
# ---------------- B ----------------
import quot118
R["B"] = quot118.R
say("== B. route 1: finite quotients of the flag ==")
say("eigenvalues of n_c t (t in T) are always {1, w, w^2}: spread", quot118.R["coset_c_eigs_const"])
for k, v in quot118.R["fixed_point_min_dist"].items(): say(f"   min over F3 of d(x, gamma x) for gamma = {k:28s}: {v:.3e}  -> {'FREE' if v > 1e-6 else 'has fixed points'}")
for k, v in quot118.R["quotients"].items(): say(f"   on F3/{k}: surviving NK obstructions {v['NK']}/8, gauge {v['gauge']}/16, H^2 flux modes {v['H2_flux']}/2, b2 = {v['b2']}")
# ---------------- C: S3 content of the flux lattices ----------------
from harmG import pullback, null_space
def harmonic_forms(S, k):
    B = {j: S.hom_basis(links118.trivial, 1, j, real=True) for j in (k - 1, k)}
    Z = B[k]; cl = null_space(S.dtriv(k) @ Z); C_ = Z @ cl
    ex = S.dtriv(k - 1) @ B[k - 1] if B[k - 1].shape[1] else np.zeros((len(Z), 0))
    H = C_ @ null_space(ex.T @ C_) if ex.shape[1] else C_
    return np.linalg.qr(H)[0]
def autmat(S, f):
    return np.array([[S.ip(f(S.M[b]), S.M[a]) for b in range(6)] for a in range(6)])
S = SP["S3S3"]; H3 = harmonic_forms(S, 3)
def blockperm(perm):
    P = np.zeros((6, 6))
    for i, j in enumerate(perm): P[2*j:2*j+2, 2*i:2*i+2] = np.eye(2)
    return P
chars = {}
for name, perm in [("e", (0, 1, 2)), ("(01)", (1, 0, 2)), ("(012)", (1, 2, 0))]:
    P = blockperm(perm); A = autmat(S, lambda X: P @ X @ P.T)
    chars[name] = float(np.trace(H3.T @ pullback(A, 3) @ H3))
say("== C. S3 action on the flux lattices ==")
say("S^3xS^3: character of the factor-permutation S3 on H^3 (e, transposition, 3-cycle):", chars, "(standard rep = 2, 0, -1)")
R["C"] = dict(S3S3_H3_character=chars, F3_H2_Rc_trace=quot118.R["R_c_on_H2_trace"], CP3_b2=resA["CP3"]["b2"])
# Y-junction feasibility: positive C_k with sum C_k w_k = 0 needs three classes forming a standard-rep orbit (sum zero)
yj = {"SU(3)/T^2": "yes (H^4 = H^2* standard rep, w1+w2+w3 = 0; doc 114)",
      "S^3xS^3": "yes (H^3 standard rep, three smoothing classes sum to zero)", "CP^3": "no (H^4 one-dimensional, single smoothing class)"}
R["C"]["y_junction"] = yj
# ---------------- D: toy IIA intersecting D6 configuration ----------------
say("== D. route 3: toy IIA intersecting-D6 configuration on T^2 x T^2 x T^2 ==")
# explicit configuration found by hand (angle bookkeeping), then verified: chi2 = 3 chi1, chi3 = 1.5 chi1, chi1 free
br = [[(1, 0), (0, 1), (0, -1)], [(1, 3), (1, -1), (1, 0)], [(2, 3), (1, 0), (1, -1)]]
def det(u, v): return u[0] * v[1] - u[1] * v[0]
def triple_count(a, b, c):
    D = det(a, b); return sum(1 for kk in range(abs(D)) if (kk * det(c, a)) % abs(D) == 0)
def angles(chi1):
    chi = [chi1, 3 * chi1, 1.5 * chi1]
    return [sum(math.atan2(chi[i] * br[x][i][1], br[x][i][0]) for i in range(3)) for x in range(3)]
susy = max(abs(np.array(angles(c1))).max() for c1 in [0.3, 1.0, 2.7])
I = [int(np.prod([det(br[x][i], br[y][i]) for i in range(3)])) for x, y in [(0, 1), (1, 2), (2, 0)]]
trip = int(np.prod([triple_count(br[0][i], br[1][i], br[2][i]) for i in range(3)]))
pair_dets = [[det(br[x][i], br[y][i]) for i in range(3)] for x, y in [(0, 1), (1, 2), (2, 0)]]
tr = (1 / 3, 0); z3 = all(abs(det(br[x][0], tr) - round(det(br[x][0], tr))) < 1e-12 for x in range(3))
say("stacks a, b, c (wrapping (n,m) on T^2_1, T^2_2, T^2_3):", br, " tori aspect ratios chi = (chi1, 3 chi1, 1.5 chi1)")
say(f"SUSY: max |theta_1 + theta_2 + theta_3| over stacks and chi1 in (0.3, 1, 2.7) = {susy:.1e};  I_ab, I_bc, I_ca = {I};  triple points = {trip}")
say(f"every pairwise intersection is a triple point (|I| = {abs(I[0])} = triple count {trip}); Z3 translation (1/3,0) of T^2_1 preserves all three stacks and cycles the 3 triple points: {z3}")
say("Acharya-Witten (hep-th/0109152): a triple point of three D6 stacks <-> cone on SU(3)/U(1)^2 with three chiral multiplets; "
    "a pairwise point <-> cone on CP^3.  rank check: b2(F3)=2 = 3 stacks - 1, b2(CP^3)=1 = 2 stacks - 1:",
    resA["F3"]["b2"] == 2 and resA["CP3"]["b2"] == 1)
say("tuning: stack c must pass through the a-b intersection in each torus -> codimension 3 in its translation moduli; "
    "generic positions give 9 pairwise points (9 cones on CP^3) carrying the same 9 chiral multiplets")
ex = dict(branes=br, I=I, triple_points=trip, susy_resid=float(susy), pair_dets=pair_dets)
found = [ex]
R["D"] = dict(n_solutions=len(found), example=ex, z3_translation=bool(ex and z3), triple_codimension=3, generic_CP3_cones=9, chiral_multiplets=9)
# ---------------- E: route 6 parity and compute estimates ----------------
say("== E. route 6 (Joyce-Karigiannis with zeros of lambda) and compute estimates ==")
# Poincare-Hopf on a closed 3-manifold: sum of indices of zeros = chi(L) = 0; nondegenerate zeros have index +-1
rng = np.random.default_rng(1180); par = []
for _ in range(2000):
    n_plus = rng.integers(0, 6); n_minus = n_plus            # forced by sum = 0
    par.append((n_plus + n_minus) % 2)
say("closed 3-manifold: chi = 0, so nondegenerate zeros of lambda (each -> a cone on CP^3, JK Sec. 8(vi)) come in +/- pairs: "
    "number of CP^3 cones is even; three alone is impossible, six (three pairs, Z3-symmetric) is allowed")
est = {
 "cohomogeneity-two (2D PDE, N=512^2, ~35 fields)": dict(unknowns=35 * 512**2, mem_GB=round(35 * 512**2 * 8 * 60 / 1e9, 1), where="this box"),
 "cohomogeneity-three (3D PDE, N=128^3, ~35 fields)": dict(unknowns=35 * 128**3, mem_GB=round(35 * 128**3 * 8 * 60 / 1e9, 1), where="cloud: 1 A100-80GB or 256 GB CPU node, ~20-60 GPU-h (~$40-200)"),
 "full 7D grid (N=32^7)": dict(unknowns=35 * 32**7, mem_GB=round(35 * 32**7 * 8 / 1e9, 0), where="infeasible"),
 "neural 3-form ansatz (1e6-1e7 params, 1e7 collocation pts)": dict(unknowns=10**7, mem_GB=40, where="cloud: 100-1000 A100-h (~$250-3000)"),
}
for k, v in est.items(): say(f"   {k}: {v}")
R["E"] = dict(JK_cone_count_parity="even", estimates=est)
# ---------------- verdict ----------------
tri = {"SU(3)/T^2": dict(chiral_b2=resA["F3"]["b2"], good=resA["F3"]["gamma_mu12_complexdim"] == 0, three_type=True),
       "CP^3": dict(chiral_b2=resA["CP3"]["b2"], good=resA["CP3"]["gamma_mu12_complexdim"] == 0 and resA["CP3"]["gamma_mu_in_0_12"] == 0, three_type=False),
       "S^3xS^3": dict(chiral_b2=resA["S3S3"]["b2"], good=resA["S3S3"]["gamma_mu12_complexdim"] == 0 and resA["S3S3"]["gamma_mu_in_0_12"] == 0, three_type=True),
       "F3/Z3": dict(chiral_b2=0, good=False, three_type=False)}
say("== triangle: (chiral b2>0, good cone, three-type flux pattern) ==")
for k, v in tri.items(): say(f"   {k:10s} {v}")
R["triangle"] = tri
R["verdict"] = dict(no_link_has_all_three=not any(v["chiral_b2"] > 0 and v["good"] and v["three_type"] for v in tri.values()),
                    free_heisenberg_quotient=False, min_NK_on_free_quotient=4, significant=False)
say("verdict:", R["verdict"])
json.dump(R, open(os.path.join(HERE, "results_routes118.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "log_routes118.txt"), "w").write("\n".join(LOG) + "\n")
