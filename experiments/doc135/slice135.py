"""Doc 135 - the tuned-coincidence slice (gauge-coupling torus T0 vs brane torus T1).
Originator: Shawn Dykes. Criteria: experiments/doc135/criteria135.json (pre-registered). Free, local."""
import json, os, sys, math, itertools
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("doc131", "doc133", "doc134"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
import joyce131 as j131
import constant134 as c134

rng = np.random.default_rng(135)
L, WL = 1.0, 1.0          # brane-circle length (doc 130) and Wilson-line period ([A] w = 1)
S = np.array([[0, -1], [1, 0]]); T = np.array([[1, 1], [0, 1]]); I2 = np.eye(2, dtype=int)
COSETS = {"I": I2, "S": S, "T": T, "ST": S @ T, "TS": T @ S, "STS": S @ T @ S}


def mob(g, z): return (g[0, 0] * z + g[0, 1]) / (g[1, 0] * z + g[1, 1])


def coeffs(z, f1, f2):
    A = np.array([[f1.real, f2.real], [f1.imag, f2.imag]])
    return np.linalg.solve(A, [z.real, z.imag])


def D1():
    rows = []
    for _ in range(4):
        T1 = complex(rng.normal() * 0.3, 0.8 + rng.random())
        tk = T1 * L / WL
        g = I2.copy()
        for _ in range(4): g = g @ (S if rng.random() < 0.5 else T)
        T0 = mob(g, tk)
        if T0.imag <= 0: g = -g; T0 = mob(g, tk)
        dj = abs(c134.jinv(mp.mpc(T0)) - c134.jinv(mp.mpc(tk))) / abs(c134.jinv(mp.mpc(tk)))
        lam = 2j * np.pi / (WL * (g[1, 0] * tk + g[1, 1]))
        f1, f2 = 2j * np.pi, 2j * np.pi * T0
        M = np.array([coeffs(lam * WL, f1, f2), coeffs(lam * T1 * L, f1, f2)])
        integral = np.allclose(M, np.round(M), atol=1e-9); det = round(abs(np.linalg.det(np.round(M))))
        rows.append(dict(T1=[T1.real, T1.imag], T0=[T0.real, T0.imag], j_rel_diff=float(dj), lattice_map_integral=bool(integral), det=det))
    ok = all(r["j_rel_diff"] < 1e-8 and r["lattice_map_integral"] and r["det"] == 1 for r in rows)
    return dict(rows=rows, codimension_complex=1, pass_=bool(ok))


def D2():
    T1 = 0.17 + 1.3j; tk = T1 * L / WL
    higgs = np.array([0.5, 0.0])                 # X = w1 = (1/2)(2 pi i)
    out = {}; count_num = 0; count_grp = 0
    for name, g in COSETS.items():
        T0 = mob(g, tk)
        if T0.imag <= 0: g = -g; T0 = mob(g, tk)
        lam = 2j * np.pi / (WL * (g[1, 0] * tk + g[1, 1]))
        st = coeffs(lam * T1 * L / 2, 2j * np.pi, 2j * np.pi * T0) % 1.0
        st = np.round(st, 9) % 1.0
        hit = bool(np.allclose(st, higgs))
        count_num += hit
        # way 2: algebra: lambda w -> (a, -c), lambda w tau -> (-b, d) in the basis (2 pi i, 2 pi i T0);
        # the brane half period (0,1)/2 lands on the Higgs point (1/2, 0) iff b is odd and d is even
        a, b, c, d = g[0, 0], g[0, 1], g[1, 0], g[1, 1]
        hit2 = bool(b % 2 == 1 and d % 2 == 0)
        count_grp += hit2
        out[name] = dict(brane_half_period_maps_to=st.tolist(), is_higgs_numeric=hit, is_higgs_F2=hit2)
    ok = count_num == 2 and count_grp == 2 and all(v["is_higgs_numeric"] == v["is_higgs_F2"] for v in out.values())
    return dict(per_coset=out, n_cosets=6, higgs_hits_numeric=count_num, higgs_hits_F2=count_grp, pass_=bool(ok))


def normaliser():
    G = j131.group(); phi = j131.phi_of()
    auts = []
    for k in range(6): auts += [j131.rot(k * math.pi / 3), j131.refl(k * math.pi / 6)]
    def in_G(M): return any(np.allclose(M, g, atol=1e-9) for g in G)
    els = []
    for perm in itertools.permutations(range(3)):
        for A in itertools.product(range(12), repeat=3):
            for s7 in (1.0, -1.0):
                M = np.zeros((7, 7))
                for i in range(3): M[2 * perm[i]:2 * perm[i] + 2, 2 * i:2 * i + 2] = auts[A[i]]
                M[6, 6] = s7
                if np.max(np.abs(j131.pull(M, phi) - phi)) > 1e-9: continue
                Mi = np.linalg.inv(M)
                if all(in_G(M @ g @ Mi) for g in G): els.append(M)
    return els


def D3():
    els = normaliser()
    forms = [j131.OMEGA.real] + list(j131.JDX)
    keep = [max(float(np.max(np.abs(j131.pull(M, f) - f))) for f in forms[:2]) for M in els]   # Re Omega (T0 cycle) and J1 dx7 (T1 cycle)
    swaps23 = sum(1 for M in els if np.max(np.abs(j131.pull(M, forms[2]) - forms[3])) < 1e-9)
    # way 1 (b): F-term of T1 on the slice (doc 134 model, Higgs vacuum k = w1)
    T1 = 0.17 + 1.3j; T0 = mob(S, T1)
    x = np.array([T0.real, T1.real, -0.1, 0.3, T0.imag, T1.imag, 1.5, 3.0])
    F, w = c134.Fterms(c134.make_W("w1", "1", 1.0), x)
    FT1 = float(np.hypot(F[2], F[3]))
    ok = len(els) == 48 and max(keep) < 1e-9 and FT1 > 1e-6 and abs(w) > 1e-6
    return dict(normaliser_size=len(els), max_change_ReOmega_or_J1dx7=max(keep), elements_swapping_J2_J3=swaps23, F_T1_on_slice=FT1, W_on_slice=[w.real, w.imag],
                note="no orbifold symmetry maps the T0 cycle to the T1 cycle; the T1 F-term is nonzero on the slice (runaway, doc 133)", pass_=bool(ok))


def D5():
    # SL(2,Z)/Gamma(2) = SL(2,F2) = S3 acting on the 3 nonzero vectors of F2^2
    vecs = [(1, 0), (0, 1), (1, 1)]
    perms = set()
    for g in COSETS.values():
        gm = g % 2
        perms.add(tuple(vecs.index(tuple((gm @ np.array(v)) % 2)) for v in vecs))
    return dict(n_distinct_perms=len(perms), group="S3 (order 6) permuting the three half periods", pass_=bool(len(perms) == 6))


def main():
    res = dict(D1=D1(), D2=D2(), D3=D3(), D5=D5())
    allp = all(res[k]["pass_"] for k in res)
    res["outcome"] = "SHAPE_COINCIDENCE_ONLY" if allp else "UNDETERMINED"
    res["originator"] = "Shawn Dykes"
    json.dump(res, open(os.path.join(HERE, "results135.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("D1", "D2", "D3", "D5")]
    lines.append(f"outcome {res['outcome']}")
    open(os.path.join(HERE, "log135.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
