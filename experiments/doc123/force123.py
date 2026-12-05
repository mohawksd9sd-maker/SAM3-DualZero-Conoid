"""Doc 123: does the three-zero datum T FORCE the brane triple-point structure?
Originator of the three-zero picture: Shawn Dykes. Pure Python/numpy, free, under 1 s.
Labels: [P] proven, [D] computed, [A] assumption."""
import json, os, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W = np.exp(2j * np.pi / 3)
K = (1 - W**2) / (1 - W)
rng = np.random.default_rng(123)


def M(w):
    return K * (w - W) / (w - W**2)


def Minv(x):
    return (x * W**2 - K * W) / (x - K)


def M1():
    th = rng.uniform(0, np.pi, 400)
    w = np.exp(2j * th)
    x = M(w)
    on_real = float(np.max(np.abs(x.imag) / (1 + np.abs(x))))
    imgs = [complex(M(1)), complex(M(W)), abs(M(W**2 * (1 + 1e-12)))]
    # conjugation intertwines with x -> 1/x
    inter = float(np.max(np.abs(M(np.conj(w)) - 1 / M(w)) / (1 + np.abs(M(w)) + 1 / np.abs(M(w)))))
    fixed = [complex(M(1)), complex(M(-1))]
    ok = on_real < 1e-12 and abs(imgs[0] - 1) < 1e-12 and abs(imgs[1]) < 1e-12 and imgs[2] > 1e10 and inter < 1e-12
    return dict(max_imag_on_RP1=on_real, M_of_1=str(imgs[0]), M_of_omega=str(imgs[1]),
                abs_M_near_omega2=imgs[2], intertwining_residual=inter,
                fixed_points_of_inversion_images=[str(f) for f in fixed],
                note="x->1/x fixes BOTH x=1 (line theta=0) and x=-1 (line theta=pi/2): T's junction is one of two fixed points",
                pass_=bool(ok))


def to_standard(w0, w1, w2):
    """Mobius map sending w1->0, w2->inf, w0->1 (cross-ratio)."""
    return lambda z: (z - w1) * (w0 - w2) / ((z - w2) * (w0 - w1))


def M2(n=2000):
    worst = 0.0
    orient = set()
    for _ in range(n):
        th = np.sort(rng.uniform(0, np.pi, 3))
        th = rng.permutation(th)
        w = np.exp(2j * th)
        f = to_standard(*w)
        # image of the unit circle must be RP1 (map is circle preserving)
        t = np.exp(1j * rng.uniform(0, 2 * np.pi, 50))
        worst = max(worst, float(np.max(np.abs(f(t).imag) / (1 + np.abs(f(t))))))
        # cyclic orientation class of the ordered triple
        a = np.angle(w[1] / w[0]) % (2 * np.pi); b = np.angle(w[2] / w[0]) % (2 * np.pi)
        orient.add(int(a < b))
    return dict(triples=n, max_imag=worst, classes_orientation_preserving=len(orient),
                classes_with_reflections=1, continuous_invariants=3 - 3,
                pass_=bool(worst < 1e-9 and len(orient) == 2))


def mobius_group_on_triple():
    """All Mobius maps permuting {0,1,inf}, as 2x2 matrices on [x:y]
    (the 6 maps x, 1/x, 1-x, 1/(1-x), x/(x-1), (x-1)/x; group S3). All are real, so they preserve RP1."""
    maps = {"id": [[1, 0], [0, 1]], "inv": [[0, 1], [1, 0]], "1-x": [[-1, 1], [0, 1]],
            "1/(1-x)": [[0, 1], [-1, 1]], "x/(x-1)": [[1, 0], [1, -1]], "(x-1)/x": [[1, -1], [1, 0]]}
    pts = {"p+": np.array([0, 1]), "j": np.array([1, 1]), "p-": np.array([1, 0])}
    def name_of(v):
        for k, q in pts.items():
            if abs(v[0] * q[1] - v[1] * q[0]) < 1e-12:
                return k
        return None
    perms = {n: {k: name_of(np.array(m) @ q) for k, q in pts.items()} for n, m in maps.items()}
    stab = [n for n, p in perms.items() if p["j"] == "j" and {p["p+"], p["p-"]} == {"p+", "p-"}]
    cyc = [n for n, p in perms.items() if all(p[k] != k for k in p)]
    return perms, stab, cyc


def A():
    perms, stab, cyc = mobius_group_on_triple()
    # T-symmetric triple without metric Z3: lines at 0, +beta, -beta with beta = 0.4
    beta = 0.4
    th = np.array([0.0, beta, -beta]) % np.pi
    gaps = np.diff(np.sort(np.r_[th, th.min() + np.pi]))
    sym = abs(M(np.exp(-2j * beta)) - 1 / M(np.exp(2j * beta))) < 1e-12
    return dict(permutations=perms, stabilizer_of_labelled_T=stab, order=len(stab),
                Z3_elements_in_full_group=cyc, Z3_in_stabilizer=bool(set(cyc) & set(stab)),
                example_beta=beta, example_sigma_symmetric=bool(sym), example_line_gaps=gaps.tolist(),
                example_has_metric_Z3=bool(np.ptp(gaps) < 1e-12),
                pass_=bool(len(stab) == 2 and not (set(cyc) & set(stab)) and sym and np.ptp(gaps) > 0.1))


def B():
    betas = np.linspace(0.05, np.pi / 2 - 0.05, 300).tolist() + [np.pi / 3]
    rows = []
    for b in betas:
        # T: sigma-symmetric triple (0, b, -b) -- conformally always equivalent to (1, 0, inf)
        w = np.exp(2j * np.array([0, b, -b]))
        # T holds iff the mirror w -> conj(w) fixes the junction line and swaps the other two
        # (then the cross-ratio map to (1, 0, inf) carries the mirror to x -> 1/x, cf. M1)
        f = to_standard(*w)
        z = np.exp(1j * rng.uniform(0, 2 * np.pi, 20))
        tsat = bool(abs(np.conj(w[0]) - w[0]) < 1e-12 and abs(np.conj(w[1]) - w[2]) < 1e-12
                    and np.max(np.abs(f(np.conj(z)) - 1 / f(z)) / (1 + np.abs(f(z)) + 1 / np.abs(f(z)))) < 1e-9)
        # S: diagonal rotation by b in all three C factors: phase 3b must be 0 mod pi
        sl = abs(np.sin(3 * b))
        rows.append((b, tsat, sl))
    sl_solutions = sorted({round(b, 9) for b, _, s in rows if s < 1e-9})
    # without the diagonal choice: (b1,b2,b3) with sum = 0 mod pi is a 2-parameter family
    a_ = 0.7
    su2 = abs(np.sin(a_ + (-a_) + 0.0))  # SU(2)-angle triple (a,-a,0): S holds without beta = pi/3
    return dict(T_satisfied_for_all_beta=all(r[1] for r in rows), n_beta=len(rows),
                SL_diagonal_solutions_in_range=sl_solutions, pi_over_3=np.pi / 3,
                SU2_angle_pair_SL_residual=su2,
                general_SL_family_dimension=2,
                pass_=bool(all(r[1] for r in rows) and len(sl_solutions) == 1 and abs(sl_solutions[0] - np.pi / 3) < 1e-8))


def C():
    # T: three points on RP1, PSL2R acts 3-transitively -> no invariant, no scale
    def act_jac(x):
        # infinitesimal generators of PSL2R on x: 1, x, x^2
        return np.array([[1, xi, xi**2] for xi in x], float)
    rank = int(np.linalg.matrix_rank(act_jac([0.3, 1.0, 2.7])))
    ends = {"r_to_0": dict(cones=["C(F3), F3=SU(3)/T^2"], link_euler=[6], isometry_dim=[8], total_link_euler=6),
            "r_to_inf": dict(cones=["C(CP3)"] * 3, link_euler=[4] * 3, isometry_dim=[10] * 3, total_link_euler=12)}
    iso = ends["r_to_0"]["total_link_euler"] == ends["r_to_inf"]["total_link_euler"] and \
        len(ends["r_to_0"]["cones"]) == len(ends["r_to_inf"]["cones"])
    return dict(group_orbit_rank_on_triples=rank, continuous_invariants_of_T=3 - rank,
                length_scale_in_T=False, ends=ends, ends_isomorphic=bool(iso),
                t_to_1_over_t_possible=bool(iso), pass_=bool(rank == 3 and not iso))


R60 = np.array([[0, -1], [1, 1]])  # 60 deg rotation in Eisenstein basis e1=1, e2=e^{i pi/3}


def I_matrix(u):
    R = [np.linalg.matrix_power(R60, k) for k in range(3)]
    def I(j, k):
        return int(round(np.prod([np.linalg.det(np.column_stack([R[j] @ np.array(f), R[k] @ np.array(f)])) for f in u])))
    return (I(0, 1), I(1, 2), I(2, 0))


def D():
    base = ((1, 1), (1, 0), (1, 0))
    alts = {"((1,1),(1,0),(1,0))": I_matrix(base),
            "((1,0),(1,0),(1,0))": I_matrix(((1, 0),) * 3),
            "((1,1),(1,1),(1,0))": I_matrix(((1, 1), (1, 1), (1, 0)))}
    eis_norm_11 = abs(1 + np.exp(1j * np.pi / 3))**2  # |1 + e^{i pi/3}|^2 = 3 = |1 - omega|^2
    R3 = np.linalg.matrix_power(R60, 3)
    orient_flip = float(np.linalg.det(-np.eye(3)))
    return dict(
        intersections={k: list(v) for k, v in alts.items()}, eisenstein_norm_1_plus_e_ipi3=eis_norm_11,
        abs_1_minus_omega_sq=abs(1 - W)**2, R60_cubed=R3.tolist(), det_minus_identity_on_R3=orient_flip,
        note="R60^3 = -1 per factor; on L = R^3 it has det -1, so the third crossing closes with reversed orientation: sign pattern (+,+,-) follows from S (odd number of complex factors)",
        pass_=bool(alts["((1,1),(1,0),(1,0))"] == (3, 3, -3) and alts["((1,0),(1,0),(1,0))"] == (1, 1, -1)
                   and alts["((1,1),(1,1),(1,0))"] == (9, 9, -9) and (R3 == -np.eye(2)).all()))


def run():
    res = dict(M1=M1(), M2=M2(), A=A(), B=B(), C=C(), D=D())
    allpass = all(v["pass_"] for v in res.values())
    res["verdict"] = dict(
        a="COMPATIBLE, not forced: labelled T has symmetry Z2 only; Z3 needs the junction to be non-special (doc 101), and a T-symmetric triple with no metric Z3 exists",
        b="COMPATIBLE, not forced: T holds for every beta; pi/3 is forced by S (special Lagrangian + same rotation in each factor), not by T",
        c="FAILS: T has zero continuous invariants and no length scale; the two ends of the +1 modulus are non-isomorphic (1 C(F3) cone, link chi 6, vs 3 C(CP3) cones, total chi 12), so no t<->1/t involution exists",
        d="COMPATIBLE as a choice only: T equally allows (1,1,-1) and (9,9,-9); the 3 is the Eisenstein norm |1-omega|^2 of the chosen lattice vector, the sign pattern follows from R60^3 = -1 (S)",
        any_forced=False, significant=False, all_tests_pass=allpass)
    with open(os.path.join(HERE, "results123.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    lines = ["doc 123 results (originator of the three-zero picture: Shawn Dykes)"]
    for k in ["M1", "M2", "A", "B", "C", "D"]:
        lines.append(f"{k}: pass={res[k]['pass_']}")
    lines.append(f"M1 intertwining residual {res['M1']['intertwining_residual']:.2e}; RP1 imag {res['M1']['max_imag_on_RP1']:.2e}")
    lines.append(f"M2 triples {res['M2']['triples']}, orientation classes {res['M2']['classes_orientation_preserving']}, invariants 0")
    lines.append(f"A stabilizer {res['A']['stabilizer_of_labelled_T']}, Z3 in stabilizer {res['A']['Z3_in_stabilizer']}, example gaps {np.round(res['A']['example_line_gaps'],4).tolist()}")
    lines.append(f"B SL diagonal solutions {res['B']['SL_diagonal_solutions_in_range']} (pi/3={np.pi/3:.9f}); T holds for all {res['B']['n_beta']} beta")
    lines.append(f"C orbit rank {res['C']['group_orbit_rank_on_triples']}, ends isomorphic {res['C']['ends_isomorphic']}")
    lines.append(f"D intersections {res['D']['intersections']}")
    for k in "abcd":
        lines.append(f"({k}) {res['verdict'][k]}")
    lines.append(f"any forced: False; significant: False; all tests pass: {allpass}")
    open(os.path.join(HERE, "log123.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    run()
