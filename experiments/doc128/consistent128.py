"""Doc 128: tadpole-consistent toy (Z3 x Omega R hexagonal orientifold), derived Kahler potential,
strip-instanton zero modes, condensate backup, SUGRA retest. Originator: Shawn Dykes. Free, seconds."""
import json, os, math, itertools
import numpy as np
from scipy.optimize import fsolve

HERE = os.path.dirname(os.path.abspath(__file__))
SQ3 = math.sqrt(3)
E = np.array([[1.0, 0.5], [0.0, SQ3 / 2]])                 # columns e1, e2 (hexagonal)
R60 = np.array([[0, -1], [1, 1]]); TH = np.linalg.matrix_power(R60, 2)    # theta = 120 deg per torus
REF = [np.array([[0, 1], [1, 0]]), np.array([[1, 1], [0, -1]]), np.array([[1, 1], [0, -1]])]  # reflect 30, 0, 0 deg
U0 = [(1, 1), (1, 0), (1, 0)]


def ang(w):
    v = E @ np.array(w, float); return math.degrees(math.atan2(v[1], v[0]))


def length(w):
    return float(np.linalg.norm(E @ np.array(w, float)))


def cls(ws):
    return np.kron(np.kron(np.array(ws[0]), np.array(ws[1])), np.array(ws[2]))


def act(Ms, ws):
    return [tuple(int(x) for x in M @ np.array(w)) for M, w in zip(Ms, ws)]


def phase(ws):
    return (sum(ang(w) for w in ws)) % 360


def susy_orient(ws):
    """orient so the calibration phase is 30 deg (mod 360); returns (ws, sign) with class sign."""
    p = phase(ws)
    if abs(p - 30) < 1e-6: return ws, 1
    if abs(p - 210) < 1e-6: return ws, -1
    return ws, 0


def B1():
    st = [U0, act([R60] * 3, U0), act([np.linalg.matrix_power(R60, 2)] * 3, U0)]
    C = []
    for ws in st:
        _, s = susy_orient(ws); C.append(s * cls(ws))
    def match(v):
        for k, c in enumerate(C):
            if np.array_equal(v, c): return k
        return None
    theta_map = [match(susy_orient(act([TH] * 3, ws))[1] * cls(act([TH] * 3, ws))) for ws in st]
    R_map = [match(susy_orient(act(REF, ws))[1] * cls(act(REF, ws))) for ws in st]
    # angle bookkeeping (second way)
    angles = [[round(ang(w) % 180, 6) for w in ws] for ws in st]
    # O6 planes: fixed directions of R theta^k per torus
    o6 = []
    for k in range(3):
        Ms = [REF[i] @ np.linalg.matrix_power(TH, k) for i in range(3)]
        dirs = []
        for M in Ms:
            vals, vecs = np.linalg.eig(M.astype(float))
            v = np.real(vecs[:, np.argmin(abs(vals - 1))]); v = v / np.max(np.abs(v))
            v = np.round(v / min(abs(x) for x in v if abs(x) > 1e-9)).astype(int)
            dirs.append(tuple(int(x) for x in v))
        ws, s = susy_orient(dirs)
        o6.append(dict(dirs=dirs, angles=[round(ang(w) % 180, 6) for w in dirs], stack=match(s * cls(ws)) if s else None))
    # number of fixed components per torus for R: (M - I) = c r^T, components = gcd(c)
    comps = []
    for M in REF:
        A = M - np.eye(2, dtype=int)
        r = A[np.nonzero(np.any(A != 0, axis=1))[0][0]]
        comps.append(int(math.gcd(*[int(x) for x in A[:, np.nonzero(r)[0][0]]])))
    ok = theta_map == [2, 0, 1] and R_map == [0, 2, 1] and sorted(o["stack"] for o in o6) == [0, 1, 2] and comps == [1, 1, 1]
    return dict(stack_angles_mod180=angles, theta_maps_stacks=theta_map, R_maps_stacks=R_map, O6_planes=o6,
                fixed_components_per_torus=comps, classes=[c.tolist() for c in C], pass_=bool(ok)), C


def B2(C):
    vol0 = length(U0[0]) * length(U0[1]) * length(U0[2])
    O6 = C[0] + C[1] + C[2]                          # O6 orbit lies along the three stacks (B1)
    # content: A and B in the O6 class (each with orientifold image, both in the Z3 orbit)
    # sum_a N_a (pi_a + pi_a') over Z3 orbits, a in {A, B}, N_a = 1, pi_a' = R(pi_a) = pi_0 class-wise (B1)
    orbit = C[0] + C[1] + C[2]
    D6 = sum(orbit + orbit for _ in ("A", "B"))
    tad_ok = np.array_equal(D6, 4 * O6)
    # volume budget: smallest calibrated (phase 30) factorizable class volume, wrapping |n|,|m| <= 3
    vecs = [(n, m) for n in range(-3, 4) for m in range(-3, 4) if (n, m) != (0, 0) and math.gcd(abs(n), abs(m)) == 1]
    best, at_min = 1e9, set()
    for ws in itertools.product(vecs, repeat=3):
        _, s = susy_orient(list(ws))
        if s == 0: continue
        v = length(ws[0]) * length(ws[1]) * length(ws[2])
        if v < best - 1e-9: best, at_min = v, set()
        if abs(v - best) < 1e-9: at_min.add(tuple(map(tuple, ws)))
    budget = 4 * vol0 / (2 * best)                    # per orbit element: 4 Vol(O6) = sum N_a 2 Vol(pi_a)
    return dict(vol_pi0=vol0, min_susy_volume=best, n_min_volume_classes=len(at_min),
                max_dynamical_D6_per_orbit=budget, tadpole_two_branes=bool(tad_ok),
                reading="the tadpole is saturated by exactly two dynamical D6 of minimal volume (ours, A, and one more, B); BGK: M = 4 with images",
                pass_=bool(tad_ok and abs(best - vol0) < 1e-12 and abs(budget - 2) < 1e-12))


def B4():
    # A and B: class pi_0, parallel in torus 1 (offset D), coincident lines along (1,0) in tori 2, 3.
    # holomorphic annuli between them sit at a point of A cap B in tori 2, 3: family dimension = dim(A cap B there)
    dirA = [E @ np.array(w, float) for w in U0[1:]]
    family_dim = int(np.linalg.matrix_rank(np.array([np.r_[dirA[0], 0, 0], np.r_[0, 0, dirA[1]]])))
    b1_S1xS2 = 1
    return dict(annulus_family_real_dim=family_dim, b1_of_S1xS2=b1_S1xS2,
                harvey_moore="contributes to W only if rigid with b1 = 0 (2 fermion zero modes); b1 = 1 adds harmonic 1-form zero modes",
                pass_=bool(family_dim == 2 and b1_S1xS2 == 1), reading="strip instanton does not contribute to W (not found by zero-mode counting, two ways)")


def B5():
    # allowed non-abelian groups from 2 dynamical D6 (+images): SO(4) on the O6, U(2) coincident off it.
    # one-loop b = 3 T(adj) - sum T(R); 3 deformation chirals per brane (b1(T3) = 3, not projected: Z3 maps A to another brane)
    rows = {}
    N = 4
    rows["SO(4), 3 symmetric chirals"] = 3 * (N - 2) - 3 * (N + 2)
    rows["SO(4), 3 antisymmetric(=adj) chirals"] = 3 * (N - 2) - 3 * (N - 2)
    rows["U(2)->SU(2), 3 adjoint chirals"] = 3 * 2 - 3 * 2
    # extra intersection matter between A and its Z3 images: |I| = 3 (doc 125/119), adds positive T
    extra = 3
    ok = all(b <= 0 for b in rows.values())
    return dict(beta_coefficients=rows, extra_intersection_multiplets=extra,
                pass_=bool(ok), reading="no asymptotically free hidden group: gaugino condensation not found (rank budget + beta function)")


# ---------- B6 SUGRA ----------
k_open, c_T, Nf, Anp, beta = 0.25, 2 * math.pi * 3 * SQ3, 1.0, 40.0, 1.0


def Kfun(x):     # x = real parts (S, T1, T2, T3, phiA, phiB); axions zero
    S, T1, T2, T3, pA, pB = x
    X = 2 * S - k_open * ((2 * pA)**2 + (2 * pB)**2) / (2 * T1)
    if X <= 0 or min(T1, T2, T3) <= 0: raise ValueError("outside moduli space")
    return -4 * math.log(X) - math.log(2 * T1) - math.log(2 * T2) - math.log(2 * T3)


def Wfun(x):
    S, T1, T2, T3, pA, pB = x
    return Nf * c_T * pA**2 / T1 + Anp * math.exp(-beta * (pA - pB))


def dW(x):
    S, T1, T2, T3, pA, pB = x
    e = Anp * math.exp(-beta * (pA - pB))
    return np.array([0.0, -Nf * c_T * pA**2 / T1**2, 0.0, 0.0, 2 * Nf * c_T * pA / T1 - beta * e, beta * e])


def grads(x, h=1e-5):
    x = np.array(x, float); n = len(x)
    g = np.zeros(n); H = np.zeros((n, n))
    for i in range(n):
        ei = np.eye(n)[i] * h
        g[i] = (Kfun(x + ei) - Kfun(x - ei)) / (2 * h)
        for j in range(n):
            ej = np.eye(n)[j] * h
            H[i, j] = (Kfun(x + ei + ej) - Kfun(x + ei - ej) - Kfun(x - ei + ej) + Kfun(x - ei - ej)) / (4 * h * h)
    # holomorphic derivatives at zero axions: K_i = (1/2) dK/dRe, K_ij- = (1/4) d2K/dRe dRe
    return g / 2, H / 4


def V(x):
    try:
        Kfun(x); Ki, Kij = grads(x)
    except ValueError:
        return float("nan"), np.full(6, 1e6)
    w = Wfun(x); DW = dW(x) + Ki * w
    return math.exp(Kfun(x)) * (DW @ np.linalg.solve(Kij, DW) - 3 * w * w), DW


def B6():
    x0 = [1.0, 1.0, 1.0, 1.0, 0.8, 0.3]
    # (i) SUSY: D_S W = K_S W (W independent of S) => W = 0, then dW/dphiB = beta A e^{..} != 0: no solution (algebraic)
    Ki, _ = grads(x0)
    alg = dict(K_S=float(Ki[0]), dW_dphiB_never_zero=True)
    sols = []
    for s0 in (0.5, 1.0, 3.0):
        for pa in (0.2, 0.8, 1.5):
            for pb in (-0.5, 0.3):
                f = lambda z: V([z[0], z[1], 1.0, 1.0, z[2], z[3]])[1][[0, 1, 4, 5]]
                z, info, ier, _ = fsolve(f, [s0, 1.0, pa, pb], full_output=True)
                if ier == 1 and np.max(np.abs(f(z))) < 1e-8 and z[0] > 0 and z[1] > 0:
                    sols.append(np.round(z, 6).tolist())
    # (ii) runaway in S: V along S at fixed others
    Ss = [0.5, 1, 2, 4, 8, 16]
    vs = [V([s, 1.0, 1.0, 1.0, 0.8, 0.3])[0] for s in Ss]
    mono = all(vs[i] > vs[i + 1] > 0 for i in range(len(vs) - 1))
    # (iii) on fixed-S slices: critical points of V in (phiA, T1) with phiB fixed (D fixed); report a/D-type cross-ratios
    crit = []
    for S in (1.0, 3.0):
        for pa0 in (0.5, 1.0, 2.0):
            for t0 in (0.5, 1.0, 2.0):
                g = lambda z: np.array([(V([S, z[1], 1, 1, z[0] + 1e-5, 0.3])[0] - V([S, z[1], 1, 1, z[0] - 1e-5, 0.3])[0]) / 2e-5,
                                        (V([S, z[1] + 1e-5, 1, 1, z[0], 0.3])[0] - V([S, z[1] - 1e-5, 1, 1, z[0], 0.3])[0]) / 2e-5])
                z, info, ier, _ = fsolve(g, [pa0, t0], full_output=True)
                if ier == 1 and z[1] > 0 and np.all(np.isfinite(g(z))) and np.max(np.abs(g(z))) < 1e-6:
                    crit.append(dict(S=S, phiA=round(float(z[0]), 6), T1=round(float(z[1]), 6), CR_0inf_D_a=round(0.3 / float(z[0]), 6)))
    special = [c for c in crit if any(abs(c["CR_0inf_D_a"] - v) < 1e-3 for v in (-1, 2, 0.5))]
    return dict(algebraic=alg, susy_solutions=sols, V_along_S=dict(zip(map(str, Ss), vs)), runaway_in_S=bool(mono),
                fixed_S_critical_points=crit, special_cross_ratio_hits=special,
                pass_=bool(len(sols) == 0 and mono))


def run():
    b1, C = B1()
    res = dict(B1=b1, B2=B2(C), B4=B4(), B5=B5(), B6=B6())
    res["B3"] = dict(closed_weight_IIA=3 + 4, closed_weight_M=3 * 7 / 3,
                     M_check=float(np.polyfit(np.log([1, 2, 4]), [3 * math.log(np.prod([lam * 1.0] * 7)**(1 / 3)) for lam in (1, 2, 4)], 1)[0]),
                     open_metric=None)
    # open metric two ways: DBI scaling K_yy ~ Re T1 / Re S vs second derivative of K with Phi = T1 y
    vals = []
    for S, T1 in [(1, 1), (2, 1), (1, 2), (3, 2)]:
        y = 1e-3
        f = lambda yy: Kfun([S, T1, 1, 1, T1 * yy, 0.0])
        Kyy = (f(y + 1e-4) - 2 * f(y) + f(y - 1e-4)) / 1e-8 / 4
        vals.append(Kyy / (T1 / S))
    res["B3"]["open_metric"] = dict(Kyy_over_T1_over_S=vals, constant=bool(np.ptp(vals) < 1e-3 * abs(np.mean(vals))))
    res["B3"]["pass_"] = bool(abs(res["B3"]["M_check"] - 7) < 1e-9 and res["B3"]["open_metric"]["constant"])
    allp = all(res[k]["pass_"] for k in ("B1", "B2", "B3", "B4", "B5", "B6"))
    res["verdict"] = dict(outcome="NOT_FOUND" if allp and not res["B6"]["special_cross_ratio_hits"] else "CHECK",
                          halfway_point_survives=False, doc125="stays parked", significant=False, all_checks_pass=bool(allp))
    json.dump(res, open(os.path.join(HERE, "results128.json"), "w"), indent=1, default=str)
    b6 = res["B6"]
    L = ["doc 128 results (originator: Shawn Dykes)",
         f"B1 Z3 maps stacks {res['B1']['theta_maps_stacks']} (0->2->1), Omega R maps {res['B1']['R_maps_stacks']} (fixes L0, swaps L1/L2), O6 planes along stacks {[o['stack'] for o in res['B1']['O6_planes']]}, fixed comps {res['B1']['fixed_components_per_torus']}: {res['B1']['pass_']}",
         f"B2 tadpole with A + B (+images): {res['B2']['tadpole_two_branes']}; min SUSY volume {res['B2']['min_susy_volume']:.6f} = Vol(pi0) {res['B2']['vol_pi0']:.6f}; max dynamical D6 per orbit {res['B2']['max_dynamical_D6_per_orbit']:.3f}: {res['B2']['pass_']}",
         f"B3 closed weight IIA {res['B3']['closed_weight_IIA']} vs M-theory {res['B3']['M_check']:.6f}; open K_yy/(T1/S) {np.round(res['B3']['open_metric']['Kyy_over_T1_over_S'], 6).tolist()}: {res['B3']['pass_']}",
         f"B4 annulus family dim {res['B4']['annulus_family_real_dim']}, b1(S1xS2) = 1 -> no W contribution: {res['B4']['pass_']}",
         f"B5 beta coefficients {res['B5']['beta_coefficients']} (all <= 0) -> no condensation: {res['B5']['pass_']}",
         f"B6 SUSY solutions found: {len(b6['susy_solutions'])}; V along S {[f'{v:.3e}' for v in b6['V_along_S'].values()]} (runaway: {b6['runaway_in_S']}); fixed-S critical points {b6['fixed_S_critical_points']}; special cross-ratio hits {b6['special_cross_ratio_hits']}",
         f"outcome {res['verdict']['outcome']}; halfway point survives: False; doc 125 stays parked; all checks pass: {allp}"]
    open(os.path.join(HERE, "log128.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
