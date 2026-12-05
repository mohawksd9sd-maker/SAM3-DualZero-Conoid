"""Doc 144 A1: the full affine normaliser of the DGKT orientifold group and its action on our brane's knob.
Originator: Shawn Dykes. Criteria: criteria144.json (pre-registered, commit 5f6d48b).
Lattice coordinates per torus: z = a + b*alpha, alpha = e^{i pi/3}; (a, b) mod Z^2. Re z = a + b/2, transverse period L = 1/2.
Way 1: exhaustive brute force in exact integer arithmetic (translations scaled by 6, mod 6).
Way 2: factorised torus-by-torus solve checked by floating-point action on random points (independent code path)."""
import itertools, json, math, os
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = np.array([[0, -1], [1, 1]])          # z -> alpha z
C = np.array([[1, 1], [0, -1]])           # z -> conj z
I2 = np.eye(2, dtype=int)


def rpow(k): return np.linalg.matrix_power(R1, k % 6)


def blk(ms, perm=(0, 1, 2)):
    """6x6: torus i (source) is sent to torus perm[i] with block ms[i]."""
    A = np.zeros((6, 6), dtype=int)
    for i, m in enumerate(ms):
        j = perm[i]; A[2 * j:2 * j + 2, 2 * i:2 * i + 2] = m
    return A


def compose(g, h):  # g o h; translations stored as integers mod 6 (true translation = c/6)
    return (g[0] @ h[0], (g[0] @ h[1] + g[1]) % 6)


def key(g): return (tuple(g[0].ravel()), tuple(g[1] % 6))


T = (blk([rpow(2)] * 3), np.zeros(6, dtype=int))
Q = (blk([rpow(2), rpow(4), I2]), np.array([2, 2, 2, 2, 2, 2]))    # (1+alpha)/3 = (1/3, 1/3) -> 6*(1/3) = 2
SIG = (blk([-C] * 3), np.zeros(6, dtype=int))


def closure(gens):
    G = {key((np.eye(6, dtype=int), np.zeros(6, dtype=int))): (np.eye(6, dtype=int), np.zeros(6, dtype=int))}
    frontier = list(G.values())
    while frontier:
        new = []
        for a in frontier:
            for g in gens:
                b = compose(g, a)
                if key(b) not in G:
                    G[key(b)] = b; new.append(b)
        frontier = new
    return list(G.values())


GAMMA = closure([T, Q, SIG])
GLIN = {}
for g in GAMMA:
    GLIN.setdefault(tuple(g[0].ravel()), []).append(g[1] % 6)


def candidates_linear():
    out = []
    for perm in itertools.permutations(range(3)):
        sgn = round(np.linalg.det(np.eye(3)[list(perm)]))
        for ks in itertools.product(range(6), repeat=3):
            # holomorphic, Omega preserved: sgn(perm) * alpha^{sum k} = 1
            ph = sgn * np.exp(1j * math.pi * sum(ks) / 3)
            if abs(ph - 1) > 1e-9: continue
            out.append((perm, ks, blk([rpow(k) for k in ks], perm)))
    return out


ALLC = np.array(list(itertools.product(range(6), repeat=6)), dtype=int)      # 46656 translations (scaled by 6)


def way1():
    surv = []
    for perm, ks, A in candidates_linear():
        Ainv = np.round(np.linalg.inv(A)).astype(int)
        mask = np.ones(len(ALLC), dtype=bool)
        for gam in (T, Q, SIG):
            M = A @ gam[0] @ Ainv
            tg = GLIN.get(tuple(M.ravel()))
            if tg is None: mask[:] = False; break
            t = (ALLC @ (np.eye(6, dtype=int) - M).T + A @ gam[1]) % 6
            ok = np.zeros(len(ALLC), dtype=bool)
            for tt in tg: ok |= np.all(t == tt, axis=1)
            mask &= ok
        for c in ALLC[mask]:
            surv.append((perm, ks, tuple(int(x) for x in c)))
    return surv


# ---------------- way 2: factorised, floating point ----------------
def act(Am, c, x): return x @ Am.T + c


def way2(rng=np.random.default_rng(144)):
    grid = [np.array(p) for p in itertools.product(range(6), repeat=2)]
    surv = set()
    for perm, ks, A in candidates_linear():
        Af = A.astype(float); Ainv = np.linalg.inv(Af)
        per_gen = []
        feasible = True
        for gam in (T, Q, SIG):
            M = np.round(A @ gam[0] @ np.round(Ainv).astype(int)).astype(int)
            tg = GLIN.get(tuple(M.ravel()))
            if tg is None: feasible = False; break
            sols = set()
            for tt in tg:
                # torus-by-torus: condition on c restricted to torus j involves only c_j (M block diagonal)
                per = []
                for j in range(3):
                    good = []
                    for cj in grid:
                        c = np.zeros(6); c[2 * j:2 * j + 2] = cj / 6.0
                        xs = rng.uniform(0, 1, (4, 6))
                        lhs = act(Af, c, act(gam[0].astype(float), gam[1] / 6.0, act(Ainv, -Ainv @ c, xs)))
                        rhs = act(M.astype(float), tt / 6.0, xs)
                        # the other tori's c are zero here; their contribution to torus j is through A c_gamma only (constant)
                        d = (lhs - rhs)[:, 2 * j:2 * j + 2]
                        if np.all(np.abs(d - np.round(d)) < 1e-9): good.append(tuple(int(v) for v in cj))
                    per.append(good)
                for combo in itertools.product(*per):
                    sols.add(tuple(v for cj in combo for v in cj))
            per_gen.append(sols)
        if not feasible: continue
        for c in set.intersection(*per_gen):
            # full floating-point confirmation on random points
            cf = np.array(c) / 6.0; ok = True
            for gam in (T, Q, SIG):
                M = np.round(A @ gam[0] @ np.round(Ainv).astype(int)).astype(int)
                xs = rng.uniform(0, 1, (6, 6))
                lhs = act(Af, cf, act(gam[0].astype(float), gam[1] / 6.0, act(Ainv, -Ainv @ cf, xs)))
                hit = False
                for tt in GLIN[tuple(M.ravel())]:
                    d = lhs - act(M.astype(float), tt / 6.0, xs)
                    if np.all(np.abs(d - np.round(d)) < 1e-9): hit = True
                ok &= hit
            if ok: surv.add((perm, ks, c))
    return surv


# ---------------- induced action on the brane D(t) = prod {Re z_i = t_i} ----------------
DIRV = np.array([-1, 2])     # i*sqrt3 = 2 alpha - 1 in lattice coordinates: the brane direction


def knob_exact(perm, ks, c):
    """Reduce h = gamma^-1 g so that h preserves the brane direction in every torus; return per target torus
    (source torus, sign, s) with t'_target = sign * t_source + s (mod L = 1/2), exact Fractions."""
    A = blk([rpow(k) for k in ks], perm); g = (A, np.array(c)); allr = []
    for gam in GAMMA:
        Ginv = np.round(np.linalg.inv(gam[0])).astype(int)
        hinv = (Ginv, (-Ginv @ gam[1]) % 6)
        h = compose(hinv, g)
        rows = []; good = True
        for i in range(3):
            j = perm[i]
            B = h[0][2 * j:2 * j + 2, 2 * i:2 * i + 2]
            # direction-preserving linear parts: z -> z, z -> conj z (Re kept); z -> -z, z -> -conj z (Re flipped)
            if np.array_equal(B, I2) or np.array_equal(B, C): sgn = 1
            elif np.array_equal(B, -I2) or np.array_equal(B, -C): sgn = -1
            else: good = False; break
            d = h[1][2 * j:2 * j + 2]
            s = (Fr(int(d[0]), 6) + Fr(int(d[1]), 12)) % Fr(1, 2)
            rows.append(dict(target=j, source=i, sign=sgn, s=s))
        if good: allr.append(tuple((r["target"], r["source"], r["sign"], r["s"]) for r in sorted(rows, key=lambda r: r["target"])))
    return frozenset(allr) if allr else None


def knob_numeric(perm, ks, c, rng):
    """Sample points of D(t) for two random t, apply g, and for every gamma with gamma^-1 g D(t) = D(t') read t';
    fit t'_j = sign t_src + s per torus. Returns the set of all reductions (independent floating-point route)."""
    A = blk([rpow(k) for k in ks], perm).astype(float); cf = np.array(c) / 6.0
    trials = []
    for trial in range(2):
        t = rng.uniform(0, 0.5, 3); pts = []
        for _ in range(8):
            s_ = rng.uniform(0, 3, 3); x = np.zeros(6)
            for i in range(3):
                b = 2 * s_[i] / math.sqrt(3); a = t[i] - b / 2; x[2 * i:2 * i + 2] = [a, b]
            pts.append(x)
        img = act(A, cf, np.array(pts)); hits = {}
        for gi, gam in enumerate(GAMMA):
            Gi = np.linalg.inv(gam[0].astype(float))
            back = act(Gi, -Gi @ (gam[1] / 6.0), img)
            dirs_ok = True
            re = back[:, 0::2] + back[:, 1::2] / 2
            r = np.mod(re, 0.5)
            if np.max(np.abs(np.angle(np.exp(4j * math.pi * (r - r[0]))))) < 1e-9: hits[gi] = r[0]
        trials.append((t, hits))
    out = set()
    for gi in set(trials[0][1]) & set(trials[1][1]):
        rows = []
        for j in range(3):
            src = perm.index(j); fit = None
            for sgn in (1, -1):
                sv = [np.mod(tr[1][gi][j] - sgn * tr[0][src], 0.5) for tr in trials]
                if abs(np.angle(np.exp(4j * math.pi * (sv[0] - sv[1])))) < 1e-8:
                    fit = (j, src, sgn, Fr(round(sv[0] * 12) % 6, 12)); break
            if fit is None: rows = None; break
            rows.append(fit)
        if rows: out.add(tuple(rows))
    return frozenset(out) if out else None


def run():
    gam_ok = len(GAMMA) == 54   # T, Q, sigma as written in DGKT generate 54 elements (3 pure Z3-point translations); see doc
    s1 = way1(); s2 = way2()
    set1 = set(s1)
    agree = set1 == s2
    rng = np.random.default_rng(7)
    maps = {}; num_agree = True; unresolved = 0
    for (perm, ks, c) in s1:
        ex = knob_exact(perm, ks, c); nu = knob_numeric(perm, ks, c, rng)
        if ex is None or nu is None: unresolved += 1; continue
        if ex != nu: num_agree = False
        for red in ex:
            m1 = red[0]
            k_ = (m1[1], m1[2], str(m1[3]))
            maps[k_] = maps.get(k_, 0) + 1
    knob_self = {k: v for k, v in maps.items() if k[0] == 0}
    new_point = any(Fr(k[2]) % Fr(1, 2) != 0 for k in knob_self)
    # modulo Gamma: count survivors / 18
    res = dict(gamma_order=len(GAMMA), gamma_ok=gam_ok, n_linear_candidates=len(candidates_linear()),
               n_survivors_way1=len(s1), n_survivors_way2=len(s2), ways_agree=agree,
               normaliser_mod_gamma=len(s1) / len(GAMMA),
               pure_translations_in_gamma=[[int(v) for v in g[1]] for g in GAMMA if np.array_equal(g[0], np.eye(6, dtype=int))],
               knob_maps_t1_count={f"t1' = {'+' if k[1] > 0 else '-'}t{k[0]+1} + {k[2]}": v for k, v in sorted(maps.items())},
               unresolved_knob_maps=unresolved, knob_exact_numeric_agree=num_agree,
               new_symmetric_point=bool(new_point),
               survivors_translation_only=sorted({c for (p, k, c) in s1 if p == (0, 1, 2) and k == (0, 0, 0)}))
    res["pass_"] = bool(gam_ok and agree and num_agree and unresolved == 0)
    return res


if __name__ == "__main__":
    r = run()
    json.dump(r, open(os.path.join(HERE, "a1_results144.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in r.items() if k != "survivors_translation_only"}, indent=1, default=str))
    print("pure translations (scaled by 6):", len(r["survivors_translation_only"]))
