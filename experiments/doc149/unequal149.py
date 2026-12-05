"""Doc 149: unequal sizes with the Z3 broken (doc 114 open door). Originator: Shawn Dykes.
Framework F149 = doc 114's invariant-sector flux balance  sum_k C_k g_k w_{t_k} = beta  (criteria149.json, committed first).
Labels: [D] computed here, [A] assumption, [R] literature."""
import itertools, json, os
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
def say(s): print(s); LOG.append(s)

# doc 114 type weights, coordinates (P12 - P13, P12 - P23) per unit C: w_0, w_1, w_2 (sum 0)
def flux_vec(typ, C=1.0, b=1.7):   # same formula as doc 114 glue114.flux_vec
    a = np.array([b, b, b], float); a[typ] = np.sqrt(b ** 2 - C / b ** 2)
    P12, P13, P23 = (a[0] * a[1]) ** 2, (a[0] * a[2]) ** 2, (a[1] * a[2]) ** 2
    return np.array([P12 - P13, P12 - P23])
W = [tuple(int(round(x)) for x in flux_vec(t)) for t in range(3)]
assert np.allclose([flux_vec(t) for t in range(3)], W, atol=1e-12)
HEX = set(W) | {(-x, -y) for x, y in W}

def group():
    """integer 2x2 matrices, det +-1, mapping the hexagon {+-w_t} onto itself (lattice automorphisms of the flux lattice)."""
    G = []
    for e in itertools.product(range(-2, 3), repeat=4):
        g = np.array(e).reshape(2, 2)
        if round(abs(np.linalg.det(g))) != 1: continue
        if {tuple(int(v) for v in g @ np.array(h)) for h in HEX} == HEX: G.append(tuple(e))
    return G
G = group()

# ---------- way 1: exact rational ----------
def solve2(a, b, v):   # v = x a + y b exactly, a, b independent
    det = a[0] * b[1] - a[1] * b[0]
    return Fr(v[0] * b[1] - v[1] * b[0], det), Fr(a[0] * v[1] - a[1] * v[0], det)
def in_cone(v, vecs):
    """exact: v is a nonnegative combination of vecs (2D, Caratheodory: at most 2 generators)."""
    if v == (0, 0): return True
    for a in vecs:
        if a[0] * v[1] - a[1] * v[0] == 0 and a[0] * v[0] + a[1] * v[1] > 0: return True
    for a, b in itertools.combinations(vecs, 2):
        if a[0] * b[1] - a[1] * b[0] == 0: continue
        x, y = solve2(a, b, v)
        if x >= 0 and y >= 0: return True
    return False
def rank_exact(M):
    M = [[Fr(x) for x in r] for r in M]; r = 0; rows, cols = len(M), len(M[0])
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r
def way1(vecs):
    """returns (positive_exists, unequal_exists, positive_family_dim)"""
    pos = all(in_cone((-v[0], -v[1]), vecs) for v in vecs)
    n = len(vecs); rk = rank_exact([[v[0] for v in vecs], [v[1] for v in vecs]]); kdim = n - rk
    if not pos: return False, False, 0
    # unequal exists iff the kernel is not span(1,...,1): kernel dim > 1, or (1,..,1) not in kernel
    ones_in = sum(v[0] for v in vecs) == 0 and sum(v[1] for v in vecs) == 0
    return True, bool(kdim > 1 or not ones_in), kdim
# ---------- way 2: linear programming ----------
def way2(vecs, beta=(0.0, 0.0)):
    n = len(vecs); A = np.array(vecs, float).T; bnd = [(1.0, 100.0)] * n
    r = linprog(np.zeros(n), A_eq=A, b_eq=np.array(beta, float) * 0, bounds=bnd, method="highs")
    if r.status != 0: return False, False
    spread = 0.0
    for i, j in itertools.permutations(range(n), 2):
        c = np.zeros(n); c[i] = -1; c[j] = 1
        rr = linprog(c, A_eq=A, b_eq=np.zeros(2), bounds=bnd, method="highs")
        if rr.status == 0: spread = max(spread, -rr.fun)
    return True, bool(spread > 1e-6)

OUT = {"W": W, "group_order": len(G)}
say("0  flux lattice: w = %s (sum %s); automorphism group of the hexagon {+-w}: order %d (expected 12 = Weyl S3 x orientation flip) [D]" % (W, tuple(map(sum, zip(*W))), len(G)))

# ---------- controls ----------
c1 = [t for t in itertools.product(range(3), repeat=3) if way1([W[i] for i in t])[0]]
c1_ratio_equal = all(not way1([W[i] for i in t])[1] for t in c1)
c2 = way1([W[0], W[1], W[2], W[0]]); c2b = way2([W[0], W[1], W[2], W[0]])
c3 = [way1([W[0]] * n)[0] or way2([W[0]] * n)[0] for n in range(3, 7)]
CTRL = dict(C1=bool(len(c1) == 6 and all(len(set(t)) == 3 for t in c1) and c1_ratio_equal),
            C2=bool(c2 == (True, True, 2) and c2b == (True, True)), C3=bool(not any(c3)))
say("C  controls: C1 reproduce doc 114 (6 all-different assignments positive, all 1:1:1): %s; C2 planted 4-arm (0,1,2,0) family dim 2 with unequal sizes, both ways: %s; C3 all-same-type never positive (n = 3..6): %s" % (CTRL["C1"], CTRL["C2"], CTRL["C3"]))

# ---------- Q1: three arms, every type and every identification map ----------
q1 = dict(configs=0, positive=0, unequal=0, disagree=0, unequal_noncollinear=0, unequal_without_flip=0, positive_without_flip=0, unequal_examples=[])
WSET = set(W)
for t in itertools.product(range(3), repeat=3):
    for gs in itertools.product(G, repeat=3):
        vecs = [tuple(int(x) for x in np.array(g).reshape(2, 2) @ np.array(W[ti])) for g, ti in zip(gs, t)]
        a = way1(vecs); b = way2(vecs) if (q1["configs"] % 1 == 0) else None
        q1["configs"] += 1; q1["positive"] += a[0]; q1["unequal"] += a[1]
        if (a[0], a[1]) != b: q1["disagree"] += 1
        noflip = all(v in WSET for v in vecs); q1["positive_without_flip"] += a[0] and noflip
        if a[1]:
            q1["unequal_noncollinear"] += rank_exact([[v[0] for v in vecs], [v[1] for v in vecs]]) == 2
            q1["unequal_without_flip"] += noflip
            if len(q1["unequal_examples"]) < 3 and sorted(vecs) not in q1["unequal_examples"]: q1["unequal_examples"].append(sorted(vecs))
say("Q1 three arms, all 27 type assignments x 12^3 identification maps = %d configurations: positive %d, positive with UNEQUAL sizes %d; way1/way2 disagreements %d. Of the unequal ones: non-collinear %d, without any orientation-reversing map %d (positive without flip: %d). Examples: %s [D]" % (q1["configs"], q1["positive"], q1["unequal"], q1["disagree"], q1["unequal_noncollinear"], q1["unequal_without_flip"], q1["positive_without_flip"], q1["unequal_examples"]))
OUT["Q1"] = q1

# ---------- Q2: n arms, identity maps ----------
q2 = {}
for n in (4, 5, 6):
    d = dict(configs=0, positive=0, unequal=0, disagree=0, max_family_dim=0)
    for t in itertools.combinations_with_replacement(range(3), n):   # order of arms is irrelevant
        vecs = [W[i] for i in t]; a = way1(vecs); b = way2(vecs)
        d["configs"] += 1; d["positive"] += a[0]; d["unequal"] += a[1]; d["disagree"] += (a[0], a[1]) != b
        if a[0]: d["max_family_dim"] = max(d["max_family_dim"], a[2])
    q2[n] = d
say("Q2 n arms (identity maps, all type multisets): %s [D]" % q2)
OUT["Q2"] = q2

# ---------- Q3: three arms with a core class beta ----------
def q3_way1(types, beta):
    vecs = [W[i] for i in types]
    # exact: positive solution of sum C_k v_k = beta  <=>  beta in the open cone ... use: if the v span R^2 and a positive
    # kernel vector exists (all-different), every beta works; otherwise beta must lie in the relative interior of cone(v).
    if way1(vecs)[0]: return True
    gens = list(set(vecs))
    if len(gens) == 1: return gens[0][0] * beta[1] - gens[0][1] * beta[0] == 0 and gens[0][0] * beta[0] + gens[0][1] * beta[1] > 0
    a, b = gens[:2]; x, y = solve2(a, b, beta); return x > 0 and y > 0
def q3_way2(types, beta):
    A = np.array([W[i] for i in types], float).T
    r = linprog(np.zeros(3), A_eq=A, b_eq=np.array(beta, float), bounds=[(1e-6, None)] * 3, method="highs"); return r.status == 0
betas = [(x, y) for x in range(-3, 4) for y in range(-3, 4) if (x, y) != (0, 0)]
q3 = {}
for types in [(0, 1, 2), (0, 0, 1), (0, 0, 0)]:
    ok1 = [b for b in betas if q3_way1(types, b)]; ok2 = [b for b in betas if q3_way2(types, b)]
    q3["".join(map(str, types))] = dict(n_beta_ok=len(ok1), agree=ok1 == ok2, sample=ok1[:4])
# for all-different types with beta != 0: sizes = particular + s(1,1,1): unequal with one modulus
A = np.array(W, float).T; part = np.linalg.lstsq(A, np.array([1.0, 2.0]), rcond=None)[0]
q3["012_example_beta_(1,2)"] = dict(particular=part.round(6).tolist(), note="C = particular + s(1,1,1), s large: all positive, pairwise differences fixed by beta")
say("Q3 three arms with a core class beta (7x7 lattice of beta != 0): %s [D within the [A] free-beta assumption]" % q3)
OUT["Q3"] = q3

# ---------- Q4: cost of breaking in the beta = 0 toy ----------
xg, wg = np.polynomial.legendre.leggauss(200)
def floor_quad(mis, R1=4.0, R2=8.0):   # doc 114 bound(): C^2 / int_annulus 2 P^2 / V^2 db on the cone, P = b^4, V = b^3
    b = R1 + (xg + 1) * (R2 - R1) / 2; wb = wg * (R2 - R1) / 2; return mis ** 2 / float(wb @ (2 * b ** 8 / b ** 6))
def floor_closed(mis, R1=4.0, R2=8.0): return 3 * mis ** 2 / (2 * (R2 ** 3 - R1 ** 3))
ds = [1e-1, 1e-2, 1e-3, 1e-4]; C = 1e-2; fq, fc = [], []
for d in ds:
    Cs = C * np.array([1 + d, 1 - d, 1.0]); mis = float(np.linalg.norm(sum(c * np.array(w) for c, w in zip(Cs, W))))
    fq.append(floor_quad(mis)); fc.append(floor_closed(mis))
slope = float(np.polyfit(np.log(ds), np.log(fq), 1)[0]); agree4 = float(max(abs(a / b - 1) for a, b in zip(fq, fc)))
zero = floor_quad(float(np.linalg.norm(sum(C * np.array(w) for w in W))))
CTRL["C4"] = bool(zero < 1e-25)
say("Q4 cost of unequal sizes (beta = 0, C = 1e-2, d = %s): forced torsion floor %s, slope %.4f (predicted 2); quadrature vs closed form max rel diff %.1e; d = 0 floor %.1e (control C4 %s) [D]" % (ds, ["%.2e" % f for f in fq], slope, agree4, zero, CTRL["C4"]))
OUT["Q4"] = dict(d=ds, floor=fq, slope=slope, ways_rel=agree4, zero=zero)

P1 = all(CTRL.values()); P2 = q1["disagree"] == 0 and all(v["disagree"] == 0 for v in q2.values()) and all(v.get("agree", True) for v in q3.values()); P3 = abs(slope - 2) < 0.02
verdict = "UNDETERMINED"
if P1 and P2 and P3:
    found = []
    if q1["unequal"]: found.append("three arms only with an orientation-reversing identification (all %d cases collinear: %s)" % (q1["unequal"], q1["unequal_noncollinear"] == 0))
    if any(v["unequal"] for v in q2.values()): found.append(">= 4 arms")
    if q3["012"]["n_beta_ok"]: found.append("a core class beta != 0")
    verdict = ("UNEQUAL_SIZES_FOUND_WITHIN_F149 via: " + "; ".join(found)) if found else "UNEQUAL_SIZES_NOT_FOUND_WITHIN_F149"
    verdict += ". Three arms, beta = 0, orientation-preserving maps (the doc 114 toy with Z3 dropped): unequal %s" % ("FOUND" if q1["unequal_without_flip"] else "NOT_FOUND_WITHIN_F149")
OUT.update(controls=CTRL, P1=P1, P2=P2, P3=P3, verdict=verdict, significant=False)
say("V  P1 %s P2 %s P3 %s -> %s. Not significant." % (P1, P2, P3, verdict))
json.dump(OUT, open(os.path.join(HERE, "results149.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "log149.txt"), "w").write("\n".join(LOG) + "\n")
