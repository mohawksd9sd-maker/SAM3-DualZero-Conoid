"""Doc 121: analytic count for the ALC (finite M-theory circle) lift of the displaced three-brane configuration, with three
C(CP^3) cone points, starting from the symmetric triple point of the hexagonal (3,3,-3) toy (doc 119).  No grid.
Leading order in the adiabatic (collapsed) regime l << |a| (l = circle length at infinity, a = brane displacement).
  A. IIA local model: three special Lagrangian planes L_k = e^{i th_k} R^3 in C^3 = R^3 (x) C; brane translations, global
     translations, the relative displacement space and its SO(3) / Z3 / SO(2) content; the displaced intersection points.
  B. ALC asymptotic spectrum in the circle-invariant (Pi_0) sector: bulk harmonic functions, brane (special Lagrangian)
     modes by degree, numerical check of the decay rates of the translation and rotation modes, and the FHN window (-3,-1).
  C. cone spectra (doc 118 engine): CP^3 goodness and configuration-symmetric positive-order modes on C(F3) and C(CP^3).
  D. topology term (doc 120), the count, the verdict against criteria121.json, and the conditional cost estimate."""
import json, math, os, sys
import numpy as np
from scipy.linalg import null_space, subspace_angles
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc118")); sys.path.insert(0, os.path.join(HERE, "..", "doc120"))
TH = [0.0, math.pi / 3, 2 * math.pi / 3]
# ---------------- A. IIA local model ----------------
def plane(t):   # real 6-vectors (x, y) for z = x + i y in R^3 (x) C
    return np.array([np.r_[math.cos(t) * e, math.sin(t) * e] for e in np.eye(3)]).T
def normal(t):
    return np.array([np.r_[-math.sin(t) * e, math.cos(t) * e] for e in np.eye(3)]).T
def so3_on_R6(G):  # G acts on the R^3 factor of R^3 (x) C
    return np.kron(np.eye(2), G)
SO3 = [np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0]], float), np.array([[0, 0, 1], [0, 0, 0], [-1, 0, 0]], float),
       np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]], float)]
def part_A():
    out = {}
    P = [plane(t) for t in TH]; N = [normal(t) for t in TH]
    # special Lagrangian phase: Omega(e^{it}e1, e^{it}e2, e^{it}e3) = e^{3it}; orientation flip when cos 3t < 0 -> real positive phase
    ph = []
    for t in TH:
        z = (P[TH.index(t)][:3] + 1j * P[TH.index(t)][3:]); val = np.linalg.det(z)
        if math.cos(3 * t) < 0: val = -val
        ph.append([round(float(val.real), 12), round(float(val.imag), 12)])
    out["SL_phase_Omega_on_oriented_planes"] = ph
    # Lagrangian check: omega = sum dx_j ^ dy_j vanishes on each plane
    Jm = np.block([[np.zeros((3, 3)), -np.eye(3)], [np.eye(3), np.zeros((3, 3))]])
    out["Lagrangian_max_omega"] = float(max(np.abs(Pk.T @ Jm @ Pk).max() for Pk in P))
    pairs = [(0, 1), (1, 2), (2, 0)]
    out["pairwise_principal_angles_over_pi"] = {f"{i}{j}": sorted(np.round(subspace_angles(P[i], P[j]) / math.pi, 10).tolist()) for i, j in pairs}
    out["pairwise_transverse"] = all(np.linalg.matrix_rank(np.hstack([P[i], P[j]])) == 6 for i, j in pairs)
    # brane translations: n_k in N_k (3 each) -> 9 parameters; global translations v in R^6 act by n_k = proj_{N_k} v
    T = np.vstack([N[k].T for k in range(3)])                     # 9 x 6
    out["brane_translations"] = 9; out["global_translation_rank"] = int(np.linalg.matrix_rank(T))
    Q = null_space(T.T)                                          # complement of the global part in R^9 (9 x 3)
    out["relative_displacement_dim"] = int(Q.shape[1])
    # SO(3) on brane-translation coordinates a_k in R^3 (n_k = N_k a_k): block diagonal G; Casimir on the quotient
    def act9(G): return np.kron(np.eye(3), G)
    Pq = Q @ Q.T
    inv = all(np.abs((np.eye(9) - Pq) @ act9(G) @ Q).max() < 1e-12 for G in SO3)
    Cas = -sum(Q.T @ act9(G) @ act9(G) @ Q for G in SO3)
    out["displacement_SO3_invariant_subspace"] = bool(inv)
    out["displacement_casimir_eigenvalues"] = np.round(np.linalg.eigvalsh(Cas), 10).tolist()   # spin 1 <-> 2
    # the displacement is n_k = i e^{i phi_k} a with phi = 0, 4pi/3, 2pi/3 (same planes; the middle normal flips sign because
    # e^{i pi/3} R^3 = e^{i 4pi/3} R^3), i.e. a = (a_1, -a_2, a_3) equal: Q spans (1,-1,1) (x) R^3
    D = np.kron(np.array([[1.0], [-1.0], [1.0]]), np.eye(3)) / math.sqrt(3)
    out["displacement_is_a_k_equal"] = bool(np.abs(Pq @ D - D).max() < 1e-12)
    # Z3: z -> e^{2 pi i/3} z maps the plane set to itself; check it preserves the displacement space and acts trivially on it
    w = 2 * math.pi / 3; R = np.block([[math.cos(w) * np.eye(3), -math.sin(w) * np.eye(3)], [math.sin(w) * np.eye(3), math.cos(w) * np.eye(3)]])
    perm = []
    for k in range(3):
        img = R @ P[k]; j = [m for m in range(3) if np.linalg.matrix_rank(np.hstack([img, P[m]])) == 3][0]; perm.append(j)
    out["Z3_permutation_of_planes"] = perm
    # induced action on translation coordinates: n_k -> R n_k lies in N_{perm k}; a'_{perm k} = N_{perm k}^T R N_k a_k
    Z = np.zeros((9, 9))
    for k in range(3):
        j = perm[k]; Z[3 * j:3 * j + 3, 3 * k:3 * k + 3] = N[j].T @ R @ N[k]
    out["Z3_on_displacement"] = np.round(Q.T @ Z @ Q, 10).tolist()
    # displaced intersection points for a = e3 (and a generic a): p in (L_j + n_j) n (L_k + n_k)
    def points(a):
        n = [N[k] @ a for k in range(3)]; pts = []
        for i, j in pairs:
            A = np.hstack([P[i], -P[j]]); s = np.linalg.solve(A, n[j] - n[i]); pts.append(n[i] + P[i] @ s[:3])
        return pts
    out_pts = {}
    for lab, a in (("a=e3", np.array([0, 0, 1.0])), ("a=generic", np.array([0.3, -0.7, 0.64]))):
        pts = points(a); d = [float(np.linalg.norm(pts[i] - pts[(i + 1) % 3])) for i in range(3)]
        span = np.linalg.matrix_rank(np.array([np.r_[np.cross(p[:3], a), np.cross(p[3:], a)] for p in pts]), 1e-10)
        # common point of all three displaced planes?
        A3 = np.vstack([N[k].T for k in range(3)]); b3 = np.concatenate([N[k].T @ (N[k] @ a) for k in range(3)])
        x, res, rk, _ = np.linalg.lstsq(A3, b3, rcond=None)
        out_pts[lab] = dict(side_lengths=[round(x_, 10) for x_ in d], equilateral=bool(np.ptp(d) < 1e-10),
                            points_lie_in_a_tensor_C=bool(span == 0), triple_point_residual=float(np.linalg.norm(A3 @ x - b3)))
    out["displaced_points"] = out_pts
    # SO(2) about e3: invariant brane translations (a_k parallel e3) and invariant global translations (x, y parallel e3)
    G3 = SO3[2]
    inv_br = null_space(act9(G3)); inv_gl = null_space(so3_on_R6(G3))
    Tinv = np.vstack([N[k].T for k in range(3)]) @ inv_gl
    out["SO2_invariant_brane_translations"] = int(inv_br.shape[1]); out["SO2_invariant_global_translations"] = int(np.linalg.matrix_rank(Tinv))
    out["SO2_invariant_relative_displacement"] = int(inv_br.shape[1] - np.linalg.matrix_rank(Tinv))
    return out
# ---------------- B. ALC asymptotic spectrum (circle-invariant sector, adiabatic) ----------------
def harmonic_poly_dims(dmax=4):
    """dimension (and SO(2)-invariant dimension) of homogeneous harmonic polynomials of degree m on R^3, by linear algebra."""
    import itertools
    out = {}
    for m in range(dmax + 1):
        mons = [e for e in itertools.product(range(m + 1), repeat=3) if sum(e) == m]
        lower = [e for e in itertools.product(range(m + 1), repeat=3) if sum(e) == m - 2] if m >= 2 else []
        L = np.zeros((max(len(lower), 1), len(mons)))
        for c, e in enumerate(mons):
            for i in range(3):
                if e[i] >= 2:
                    f = list(e); f[i] -= 2; L[lower.index(tuple(f)), c] += e[i] * (e[i] - 1)
        H = null_space(L) if lower else np.eye(len(mons))
        # SO(2) about z: invariant harmonic polys are functions of (x^2+y^2, z): count via the rotation generator on monomials
        G = np.zeros((len(mons), len(mons)))
        for c, e in enumerate(mons):    # (x d_y - y d_x) monomial action
            if e[1] >= 1: f = (e[0] + 1, e[1] - 1, e[2]); G[mons.index(f), c] += e[1]
            if e[0] >= 1: f = (e[0] - 1, e[1] + 1, e[2]); G[mons.index(f), c] -= e[0]
        inv = null_space(np.vstack([L if lower else np.zeros((0, len(mons))), G]))
        out[m] = dict(dim=int(H.shape[1]), SO2_dim=int(inv.shape[1]))
    return out
def decay_rate_check():
    """leading-order harmonic function h = 1 + sum_k q / rho_k (q = l/2 in units l = 1); fit the decay rate of the change
    of h far from the planes for a brane translation (expected -2) and a brane rotation inside the SL Grassmannian (expected -1)."""
    P = [plane(t) for t in TH]
    def h(x, planes):
        return 1 + sum(0.5 / np.linalg.norm(x - Pk @ (Pk.T @ x) - c) for Pk, c in planes)
    base = [(Pk, np.zeros(6)) for Pk in P]
    trans = [(P[0], normal(0) @ np.array([0, 0, 1e-3]))] + base[1:]
    # rotation: L_0 -> exp(eps * i S) R^3 with S symmetric traceless (stays special Lagrangian)
    S = np.diag([1.0, -1.0, 0.0]); eps = 1e-3
    U = np.eye(3) + 1j * eps * S; z = U; Pr = np.vstack([z.real, z.imag]); Pr, _ = np.linalg.qr(Pr)
    rot = [(Pr, np.zeros(6))] + base[1:]
    dirv = np.array([0.31, -0.52, 0.18, 0.44, 0.27, -0.58]); dirv /= np.linalg.norm(dirv)
    rs = np.array([1e2, 1e3, 1e4])
    out = {}
    for lab, cfg, amp in (("translation", trans, 1e-3), ("rotation", rot, eps)):
        dh = np.array([abs(h(r * dirv, cfg) - h(r * dirv, base)) / amp for r in rs])
        out[lab] = round(float(np.polyfit(np.log(rs), np.log(dh), 1)[0]), 4)
    return out
def part_B():
    hp = harmonic_poly_dims(4)
    rows = []
    rows.append(dict(sector="bulk harmonic h on R^6 minus planes, bounded", rate=0, U1=1, SO2U1=1, meaning="circle length l (asymptotic constant of h)"))
    for m in range(1, 5):
        rows.append(dict(sector=f"brane SL modes, psi harmonic of degree {m} on each plane", rate=m - 3, U1=3 * hp[m]["dim"], SO2U1=3 * hp[m]["SO2_dim"],
                         meaning={1: "translations", 2: "rotations within the SL Grassmannian SU(3)/SO(3) (change the asymptotic planes)"}.get(m, "growing deformations")))
    rows.append(dict(sector="decaying harmonic h with no new sources", rate="<0", U1=0, SO2U1=0, meaning="none (Liouville; bounded harmonic functions extend across codim-3 sets)"))
    rows.append(dict(sector="decaying Ricci-flat deformations of the flat base C^3", rate="<0", U1=0, SO2U1=0, meaning="none (Bishop-Gromov rigidity)"))
    rows.append(dict(sector="flat connections on C^3 minus the planes", rate=0, U1=0, SO2U1=0, meaning="none (complement of codim-3 planes is simply connected)"))
    window = (-3, -1)
    inwin = [r for r in rows if isinstance(r["rate"], int) and window[0] < r["rate"] < window[1]]
    return dict(harmonic_poly_dims=hp, rows=rows, FHN_window=list(window), in_window=inwin,
                window_U1=sum(r["U1"] for r in inwin), window_SO2U1=sum(r["SO2U1"] for r in inwin), decay_rate_fit=decay_rate_check(),
                SL_Grassmannian_dim=5)
# ---------------- C. cone spectra ----------------
def part_C(mu_max=36.0 + 1e-6):
    from links118 import build, reps, spectrum
    sp = build(); F, C = sp["F3"], sp["CP3"]
    def centralizer(S, X):
        full = S.full(); ip = S.ip
        M = np.array([[ip(X @ E - E @ X, G) for E in full] for G in full]); ns = null_space(M, rcond=1e-9)
        return [sum(ns[a, c] * full[a] for a in range(len(full))) for c in range(ns.shape[1])]
    def zero(A_list, act, dim):
        M = np.vstack([act(Y) for Y in A_list]); return null_space(M, rcond=1e-8)
    res = {}
    for key, S, X in (("F3", F, 1j * np.diag([1, 1, -2]) / 3), ("CP3", C, 1j * np.diag([1, 1, -1, -1]) / 2)):
        cen = centralizer(S, X); rows = []
        for lab, act, dim, cas in reps(key, S):
            u1 = zero([X], act, dim).shape[1]; sym = zero(cen, act, dim).shape[1]
            for m in spectrum(S, act, dim, mu_max=mu_max):
                mu = max(m["mu"], 0.0); lp = (-7 + math.sqrt(1 + 4 * mu)) / 2
                rows.append(dict(rep=lab, dimV=dim, mu=round(mu, 6), mult=m["mult"], gamma_mult=m["gamma_mult"], lam_plus=round(lp, 6),
                                 U1_dim=m["mult"] * u1, sym_dim=m["mult"] * sym))
        pos = sorted([r for r in rows if r["lam_plus"] > 1e-6 and r["sym_dim"] > 0], key=lambda r: r["lam_plus"])
        pos_u1 = sorted([r for r in rows if r["lam_plus"] > 1e-6 and r["U1_dim"] > 0], key=lambda r: r["lam_plus"])
        win = [r for r in rows if -3 < r["lam_plus"] <= 1e-9 and r["mu"] > 1e-9]
        res[key] = dict(centralizer_dim=len(cen), rows=rows, lowest_positive_sym=(pos[0] if pos else None),
                        lowest_positive_U1=(pos_u1[0] if pos_u1 else None), has_mu30_sym=any(abs(r["mu"] - 30) < 1e-6 and r["sym_dim"] > 0 for r in rows),
                        good=all(r["gamma_mult"] == 0 for r in win), reps_scanned=[r[0] for r in reps(key, S)])
    return res
# ---------------- D. count, verdict, cost ----------------
def part_D(A, B, C, T):
    req = dict(U1=A["global_translation_rank"] + 2, SO2U1=A["SO2_invariant_global_translations"])
    modes = dict(U1=B["window_U1"], SO2U1=B["window_SO2U1"])
    table = {}
    for sec in ("U1", "SO2U1"):
        table[sec] = [dict(T0=t0, ALC_window_modes=modes[sec], required=req[sec], excess=t0 + modes[sec] - req[sec],
                           excess_with_l_and_dilation=t0 + modes[sec] + 1 - (req[sec] + 1)) for t0 in sorted({T["T0_expected"], T["T0_upper"]})]
    min_ex = {sec: min(r["excess"] for r in table[sec]) for sec in table}
    return dict(required=req, framings="cancel (appear in the virtual dimension and are automatic for any solution)",
                KL_CS_obstructions="n-1 = 2, ineffective (KL Thm 6.13 argument; extension to CS-ALC assumed)", table=table, min_excess=min_ex)
def cost_estimate():
    """paid next step: numerical construction of the SO(2) x Z3 x U(1)-invariant lift in the adiabatic regime (5D elliptic system)."""
    fields = 28                          # circle-invariant G2 data: base metric 21 + h 1 + connection 6 (gauge-fixed)
    rows = []
    for Nn, krylov, hours in ((32, 40, (10, 30)), (48, 40, (48, 96))):
        pts = Nn ** 5 / 3                # Z3 fundamental domain
        mem = pts * fields * 8 * (krylov + 10) / 1e9
        gpus = max(1, math.ceil(mem / 60)); gpus = 8 if gpus <= 8 else 8 * math.ceil(gpus / 8)
        lo, hi = hours; price = (3.57, 4.69)
        rows.append(dict(N=Nn, grid_points=int(pts), memory_GB=round(mem), H100s=gpus, wall_hours=[lo, hi],
                         usd=[round(gpus * lo * price[0], -1), round(gpus * hi * price[1], -1)]))
    tot = [sum(r["usd"][0] for r in rows), sum(r["usd"][1] for r in rows)]
    return dict(label="CONDITIONAL estimate (order of magnitude, factor ~3 uncertainty)", prices_usd_per_H100_hour=[3.57, 4.69],
                price_source="gpueconomy.com H100 SXM median $3.57 and Lambda $4.69, RunPod Secure $4.39, read 2026-12-05", stages=rows, total_usd=tot,
                free_step_first="the first adiabatic correction (order l/|a|) is a linear elliptic problem on the flat base with explicit sources; solving it on the box tests for an obstruction at that order before any money is spent")
def run():
    import count120
    A = part_A(); B = part_B(); C = part_C(); T = count120.part_C(); D = part_D(A, B, C, T)
    crit = json.load(open(os.path.join(HERE, "criteria121.json")))
    P1 = all(v >= 1 for v in D["min_excess"].values())
    pts = A["displaced_points"]
    P2 = (A["relative_displacement_dim"] == 3 and np.allclose(A["displacement_casimir_eigenvalues"], 2) and A["displacement_SO3_invariant_subspace"]
          and all(v["equilateral"] and v["triple_point_residual"] > 1e-6 and min(v["side_lengths"]) > 1e-6 for v in pts.values())
          and all(np.allclose(v, [1 / 3] * 3) for v in A["pairwise_principal_angles_over_pi"].values())
          and all(abs(p[1]) < 1e-9 and p[0] > 0 for p in A["SL_phase_Omega_on_oriented_planes"]))
    P3 = C["CP3"]["good"] and C["F3"]["lowest_positive_sym"] is not None and C["CP3"]["lowest_positive_sym"] is not None
    outcome = "POSITIVE_CONDITIONAL" if (P1 and P2 and P3) else ("NEGATIVE" if (not P1 or not P2) else "INCONCLUSIVE")
    verdict = dict(P1=P1, P2=P2, P3=P3, outcome=outcome, strict_doc120_reading="INCONCLUSIVE (no theorem covers ALC ends with circle fibres collapsing along branes that reach infinity)",
                   significant=False, why_not_significant="a conditional, leading-order count that agrees with the IIA brane picture (BPS D6 branes have position moduli); no existence proof",
                   criteria_file=crit["title"])
    R = dict(A=A, B=B, C=C, topology_doc120=T, D=D, verdict=verdict, cost=(cost_estimate() if outcome == "POSITIVE_CONDITIONAL" else "not produced"))
    json.dump(R, open(os.path.join(HERE, "results121.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    L = []
    L.append("doc 121: ALC (finite-circle) count, leading adiabatic order")
    L.append(f"A. SL phases {A['SL_phase_Omega_on_oriented_planes']}  Lagrangian max {A['Lagrangian_max_omega']:.1e}  pair angles/pi {A['pairwise_principal_angles_over_pi']}")
    L.append(f"   brane translations 9, global rank {A['global_translation_rank']}, relative displacement {A['relative_displacement_dim']}, SO(3) Casimir {A['displacement_casimir_eigenvalues']}, a_k equal: {A['displacement_is_a_k_equal']}")
    L.append(f"   Z3 permutation {A['Z3_permutation_of_planes']}, Z3 on displacement {A['Z3_on_displacement']}")
    L.append(f"   displaced points {A['displaced_points']}")
    L.append(f"   SO(2)-invariant: brane {A['SO2_invariant_brane_translations']}, global {A['SO2_invariant_global_translations']}, relative {A['SO2_invariant_relative_displacement']}")
    for r in B["rows"]: L.append(f"B. {r}")
    L.append(f"   window {B['FHN_window']}: U1 {B['window_U1']}, SO2xU1 {B['window_SO2U1']}; decay-rate fit {B['decay_rate_fit']}")
    for key in ("F3", "CP3"):
        c = C[key]
        L.append(f"C. {key}: centralizer dim {c['centralizer_dim']}, good {c['good']}, lowest positive symmetric {c['lowest_positive_sym']}, lowest positive U1 {c['lowest_positive_U1']}, mu=30 symmetric {c['has_mu30_sym']}")
        for r in c["rows"]:
            if r["U1_dim"] or r["sym_dim"]: L.append(f"   {r}")
    L.append(f"D. topology T0 in [{T['T0_expected']},{T['T0_upper']}], b2 {T['b2_M']}, b3 {T['b3_M']}")
    for sec in D["table"]: L.append(f"   {sec}: {D['table'][sec]}")
    L.append(f"verdict {verdict}")
    L.append(f"cost {R['cost']}")
    open(os.path.join(HERE, "log121.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
    return R
if __name__ == "__main__":
    run()
