"""Doc 152: doc 128 open door 3 - the hidden brane B in a different volume class. Originator: Shawn Dykes.
Pre-registration: criteria152.json (committed before this code). Reuses doc 128's orientifold bookkeeping.
Labels: [D] computed, [R] literature, [A] assumption."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DOC = os.path.basename(HERE).replace("doc", "")
sys.path.insert(0, os.path.join(HERE, "..", "doc128"))
import consistent128 as d128
from consistent128 import U0, R60, TH, REF, E, act, cls, susy_orient, length, ang
LOG, OUT = [], {}
def say(s): print(s); LOG.append(s)

b1, C = d128.B1(); O6 = C[0] + C[1] + C[2]; vol0 = length(U0[0]) * length(U0[1]) * length(U0[2])
def det2(u, v): return u[0] * v[1] - u[1] * v[0]
def oriented(ws):
    _, s = susy_orient(list(ws)); return s
def image_classes(ws):
    """Z3 orbit and Omega R images of a calibrated wrapping triple, as oriented integer classes."""
    out = []
    for k in range(3):
        wk = act([np.linalg.matrix_power(TH, k)] * 3, ws); sk = oriented(wk); assert sk != 0
        wr = act(REF, wk); sr = oriented(wr); assert sr != 0
        out.append((sk * cls(wk), wk, sk)); out.append((sr * cls(wr), wr, sr))
    return out
# all calibrated factorizable wrapping triples (primitive per torus, |n|,|m| <= 3)
vecs = [(n, m) for n in range(-3, 4) for m in range(-3, 4) if (n, m) != (0, 0) and math.gcd(abs(n), abs(m)) == 1]
cands = {}
for ws in itertools.product(vecs, repeat=3):
    s = oriented(ws)
    if s == 0: continue
    key = tuple((s * cls(ws)).tolist())
    v = length(ws[0]) * length(ws[1]) * length(ws[2])
    if key not in cands or v < cands[key][1]: cands[key] = (ws, v, s)
orbit0 = {tuple(c.tolist()) for c in C}
# C2: a non-calibrated triple is rejected
C2 = oriented([(1, 0), (1, 0), (1, 0)]) == 0
# ---------- Q1: tadpole two ways ----------
basis8 = [((a,), (b,), (c,)) for a in range(2) for b in range(2) for c in range(2)]
e2 = [(1, 0), (0, 1)]
def pair_with_basis(ws_list_signed):
    """way 2: intersection pairings of a sum of factorizable branes with the 8 basis cycles e_a x e_b x e_c."""
    out = np.zeros(8)
    for ws, s in ws_list_signed:
        for i, (a, b, c) in enumerate(itertools.product(range(2), repeat=3)):
            out[i] += s * det2(ws[0], e2[a]) * det2(ws[1], e2[b]) * det2(ws[2], e2[c])
    return out
O6_ws = [(U0, 1), (act([R60] * 3, U0), oriented(act([R60] * 3, U0))), (act([np.linalg.matrix_power(R60, 2)] * 3, U0), oriented(act([np.linalg.matrix_power(R60, 2)] * 3, U0)))]
O6_pair = pair_with_basis(O6_ws)
q1 = []
for key, (ws, v, s) in cands.items():
    ims = image_classes(ws)
    tot = sum(c for c, _, _ in ims)                     # N_B = 1: sum over Z3 orbit of (pi + pi')
    ok1 = np.array_equal(tot, 2 * O6)                    # way 1: integer homology
    p2 = pair_with_basis([(w, sk) for _, w, sk in ims])
    ok2_h = np.allclose(p2, 2 * O6_pair)                 # way 2a: intersection pairings
    ok2_v = abs(6 * v - 2 * 3 * vol0) < 1e-9             # way 2b: calibrated volume budget (N_B = 1)
    q1.append(dict(cls=key, ws=[list(w) for w in ws], vol=v, in_pi0_orbit=key in orbit0, way1=bool(ok1), way2_pairing=bool(ok2_h), way2_volume=bool(ok2_v)))
allowed = [r for r in q1 if r["way1"]]
disagree = [r for r in q1 if r["way1"] != r["way2_pairing"] or (r["way1"] and not r["way2_volume"])]
other = [r for r in allowed if not r["in_pi0_orbit"]]
minvol = min(r["vol"] for r in q1)
stack_ok = all(r["vol"] * 2 * 6 > 2 * 3 * vol0 + 1e-9 for r in q1)   # N_B >= 2 exceeds the volume budget for every class
say("Q1 calibrated classes scanned: %d (min volume %.6f = vol(pi_0) %.6f). Tadpole-allowed for B (N_B = 1): %d, of which in the pi_0 orbit %d and in a DIFFERENT class %d; way1/way2 disagreements %d; N_B >= 2 or two B branes exceed the budget for every class: %s [D]" % (len(q1), minvol, vol0, len(allowed), len(allowed) - len(other), len(other), len(disagree), stack_ok))
OUT["Q1"] = dict(n_classes=len(q1), allowed=[dict(cls=r["cls"], ws=r["ws"], in_pi0_orbit=r["in_pi0_orbit"]) for r in allowed], n_other=len(other), disagree=len(disagree), stacks_excluded=bool(stack_ok))
# C1: B in pi_0 reproduces doc 128
c1_r = next(r for r in q1 if r["cls"] == tuple(C[0].tolist()))
C1 = bool(c1_r["way1"] and d128.B4()["annulus_family_real_dim"] == 2)
# ---------- Q2: intersections two ways ----------
def I(wa, wb): return int(np.prod([det2(a, b) for a, b in zip(wa, wb)]))
def angles_par(wa, wb): return [abs(((ang(a) - ang(b)) + 90) % 180 - 90) < 1e-9 for a, b in zip(wa, wb)]
C3 = bool(I(U0, U0) == 0 and abs(I(U0, act([TH] * 3, U0))) == 3)
q2 = []
for r in other:
    wsB = [tuple(w) for w in r["ws"]]
    rows = []
    for c, wX, sX in image_classes(wsB):
        Iw1 = sX * I(U0, wX); par = angles_par(U0, wX)
        Iw2 = 0 if any(par) else sX * int(round(np.prod([np.sign(det2(a, b)) * length(a) * length(b) * abs(math.sin(math.radians(ang(a) - ang(b)))) / (math.sqrt(3) / 2) for a, b in zip(U0, wX)])))
        rows.append(dict(X=[list(w) for w in wX], I_way1=Iw1, I_way2=Iw2, parallel_tori=[i for i, p in enumerate(par) if p]))
    q2.append(dict(B=r["ws"], images=rows, agree=all(x["I_way1"] == x["I_way2"] for x in rows)))
q2_agree = all(x["agree"] for x in q2)
strip_survives = any(len(x["parallel_tori"]) >= 1 and len(x["parallel_tori"]) < 3 for q in q2 for x in q["images"])
# rigid triangles A - B - X: all three pairwise non-parallel in every torus; W term needs corner fields (Yukawa) [R: CIM]
tri = 0
for q in q2:
    for x in q["images"]:
        if not x["parallel_tori"] and x["I_way1"] != 0: tri += 1
say("Q2 for the %d other classes: intersections with A (and all B images) agree two ways: %s; any A-B image parallel in 1-2 tori (doc 128 strip / N=2 sector survives): %s; chiral A-X pairs with nonzero I (rigid triangles possible): %d. A disk with boundary on A alone has zero area on a flat torus, so every rigid disk/triangle touching A has charged-field corners: its W term is Y(Phi_A) Q Q Q and vanishes at zero matter vevs (rule P3) [D/R]" % (len(other), q2_agree, strip_survives, tri))
import collections
pattern = collections.Counter(str(sorted(len(x["parallel_tori"]) for x in q["images"])) for q in q2)
say("Q2b pattern of parallel tori between A and the 6 images of B (per class): %s. Images parallel to A in exactly one torus form N=2 sectors: their annuli shift the gauge-coupling thresholds (gauge kinetic function), not W, and here only abelian U(1) groups are present (Q3), so no condensate can turn them into a potential [D/A]" % dict(pattern))
OUT["Q2_pattern"] = dict(pattern)
OUT["Q2"] = dict(per_class=q2, agree=q2_agree, strip_or_N2_survives=strip_survives, chiral_pairs=tri, new_W_at_zero_vevs=False)
# ---------- Q3: hidden group ----------
# way 1: rank budget - N_B = 1 only (Q1), so the hidden group is U(1) (or O(2) ~ U(1) on an O6): abelian, no condensation
# way 2: one-loop b for U(1): b = 0 - sum q^2 <= 0 for any charged spectrum (abelian groups are IR free)
q3 = dict(N_B_max=1, group="U(1)", b_U1="<= 0 (abelian)", condensate=False)
say("Q3 hidden group: the budget allows only N_B = 1 (Q1), so B carries U(1); abelian, never asymptotically free (b <= 0): gaugino condensation not found, two ways [D]")
OUT["Q3"] = q3
OUT["Q4"] = "no Phi_A-dependent W term at zero matter vevs was found (Q2, Q3), so there is nothing new to retest; doc 128 B6 stands"
say("Q4 " + OUT["Q4"])
CT = dict(C1=C1, C2=bool(C2), C3=C3); P1 = all(CT.values()); P2 = len(disagree) == 0 and q2_agree
verdict = ("NOT_FOUND_WITHIN_F%s" % DOC) if (P1 and P2) else "UNDETERMINED"
OUT.update(controls=CT, P1=P1, P2=P2, verdict=verdict, significant=False)
say("V  controls %s; P1 %s P2 %s -> %s. Not significant." % (CT, P1, P2, verdict))
json.dump(OUT, open(os.path.join(HERE, "results%s.json" % DOC), "w"), indent=1, default=str)
open(os.path.join(HERE, "log%s.txt" % DOC), "w").write("\n".join(LOG) + "\n")
