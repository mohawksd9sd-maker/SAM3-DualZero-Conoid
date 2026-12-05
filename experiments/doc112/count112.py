"""Doc 112: count 'pair' vs 'self' associative objects for three S3-related SU(3)/T^2 cone points; Koide needs
n_pair/n_self = 4 with relative phase pi and equal volumes (doc 111). Originator of the question: Shawn Dykes.
Labels: [D] derived/computed here, [R] literature (verified this run), [I] measured input, [A] assumption,
[AN] analogy, [C] conjecture/heuristic, [E] failure, [U] unknown."""
import json, math, os, itertools
import numpy as np
import sympy as sp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
ME, MMU, MTAU, STAU = 0.51099895000, 105.6583755, 1776.93, 0.09   # PDG 2024 [I]

# ---------------- 0. dictionary: pair/self ratio -> b/a -> Q ----------------
# doc 110: B = a e1^2 + b e2 = a p2 + (2a+b) e2 ; self coefficient a, pair coefficient (2a+b): r = pair/self = 2 + b/a.
# Vacuum B = 0: e2/e1^2 = -a/b, Q = p2/e1^2 = 1 - 2 e2/e1^2 = 1 + 2a/b.
r, k = sp.symbols("r k")
Q_r = sp.simplify(1 + 2 / (r - 2))
Q_k = sp.simplify(Q_r.subs(r, -k))
assert sp.simplify(Q_k - k / (k + 2)) == 0
def Q_of_k(kk): return kk / (kk + 2)
say("0  r = pair/self = 2 + b/a; B = 0 gives Q = 1 + 2/(r-2). With relative phase pi, r = -k (k = n_pair/n_self x e^{-(V_pair-V_self)}): Q = %s. Physical 1/3 <= Q < 1 needs k >= 1; k = 4 -> b/a = -6, Q = 2/3 (Koide). Phase 0 (r = +k >= 0) gives Q outside [1/3, 1]: no positive-mass vacuum [D]" % sp.factor(Q_k))
OUT["0"] = dict(Q_k4=float(Q_of_k(4)), Q_k1=float(Q_of_k(1)), b_over_a_k4=-4 - 2)

# ---------------- 1. local Bryant-Salamon model on Lambda^2_-(CP^2) ----------------
# metric g = (1+t^2)^{1/2} g_CP2 + (1+t^2)^{-1/2} g_fibre (t = fibre radius; standard BS profile, up to constants).
t, rho = sp.symbols("t rho", positive=True)
# asymptotically: base coefficient ~ t, fibre-radial ~ dt^2/t; rho^2 = 4 t gives the cone d rho^2 + (rho^2/4)(...)
base = sp.sqrt(1 + t ** 2) / t                       # ratio to the conical coefficient t
dev = sp.series(base.subs(t, rho ** 2 / 4) - 1, rho, sp.oo, 6).removeO()
rate = sp.degree(sp.Poly(sp.expand(dev * rho ** 8), rho)) - 8 if dev != 0 else None
say("1a BS metric on Lambda^2_-(CP^2): base coefficient (1+t^2)^{1/2} = t(1 + %s), with rho^2 = 4t -> deviation from the cone ~ rho^%d: rate -4, matching Karigiannis (arXiv:0807.3346) [D]" % (sp.simplify(dev), rate))
# homology: Lambda^2_- CP^2 retracts onto CP^2
betti_X = [1, 0, 1, 0, 1, 0, 0, 0]
say("1b X = Lambda^2_-(CP^2) retracts to CP^2: b_k(X) = %s, so H^3(X) = 0 and phi is exact; for any compact associative N, vol(N) = int_N phi = 0 by Stokes -> NO compact associatives in the local model: n_pair = n_self = 0, the ratio is 0/0 [D/E]" % betti_X[:5])
say("1c with KMO's form phi = v^3 vol_V + u^2 v dtheta (Karigiannis-Min-Oo, math/0412312, sec 4) the fibre metric is v^2 g_V, so phi|fibre = v^3 vol_V = vol(fibre): every fibre R^3 is associative [D]. Its sphere at infinity is the twistor fibre, so fibre(p) is asymptotic to the doc 111 cone over a twistor fibre: resolution i caps family i (base CP^2 = family parameter space); families j != i are not capped [D]. KMO: line subbundles over minimal surfaces in CP^2 are associative (lines, conics, ... : infinitely many families) and the zero section is coassociative and rigid [R] -> no finite count of non-compact associatives either [E]")
OUT["1"] = dict(rate=int(rate), b3=betti_X[3], compact_assoc=0)

# ---------------- 2. AW 0/1/inf sphere: arcs on the thrice-punctured sphere ----------------
# MCG of S^2 minus {0,1,inf} is S3 (finite). Essential simple arcs: between distinct punctures p,q: unique (the
# complement of {p,q,r} disk argument); from p back to p: must separate q from r -> unique.  => 3 pair + 3 self.
# brute-force check with the S3 (anharmonic) action on endpoint data:
pts = [0, 1, 2]
arcs = [tuple(sorted(e)) for e in itertools.combinations(pts, 2)] + [(p, p) for p in pts]
n_pair_aw, n_self_aw = sum(1 for a in arcs if a[0] != a[1]) // 3, sum(1 for a in arcs if a[0] == a[1]) // 3
say("2  AW 0/1/inf sphere (doc 103/110): essential simple arcs on the pair of pants: %d per pair, %d per point (finite MCG = S3). Ratio 1 -> b/a = -3, Q = %.4f = 1/3: all masses equal [D/E]" % (n_pair_aw, n_self_aw, Q_of_k(n_pair_aw / n_self_aw)))
OUT["2"] = dict(n_pair=n_pair_aw, n_self=n_self_aw, Q=Q_of_k(1))

# ---------------- 3. 'ends' model: S3-equivariant bonding of associative cone ends ----------------
# Each cone point a carries labelled ends; an end either caps (self cycle through a only) or bonds to an end at
# another point (pair cycle, an S^3 through two points). Global S3 permutes points; the stabiliser (bc) of a acts
# on a's labels. Equivariant rule = per (bc)-orbit of labels: cap, or (x->b, sx->c), or (x->c, sx->b); a fixed
# label can only cap. n_self = #caps, n_pair (per unordered pair) = #ends at a sent to b.
def rules(labels, act):
    orbits, seen = [], set()
    for x in labels:
        if x in seen: continue
        o = {x, act(x)}; seen |= o; orbits.append(sorted(o))
    fixed = [o for o in orbits if len(o) == 1]; pairs = [o for o in orbits if len(o) == 2]
    res = []
    for choice in itertools.product(range(3), repeat=len(pairs)):
        m = sum(1 for c in choice if c)
        res.append((len(fixed) + 2 * (len(pairs) - m), m))
    return res, len(fixed), len(pairs)
sw = {"a": "a", "b": "c", "c": "b"}
schemes = {
  "one_per_family (k=3)": ([f for f in "abc"], lambda f: sw[f]),
  "chi(S^2)=2 per family (k=6)": ([(f, s) for f in "abc" for s in "+-"], lambda x: (sw[x[0]], x[1])),
  "chi(CP^2)=3 per family, Weyl-labelled (k=9)": ([(f, q) for f in "abc" for q in "abc"], lambda x: (sw[x[0]], sw[x[1]])),
}
S3res, tot, hits = {}, 0, 0
for name, (lab, act) in schemes.items():
    rs, nf, npr = rules(lab, act)
    ratios = sorted({(m / s if s else float("inf")) for s, m in rs})
    mx = max(rs, key=lambda sm: sm[1]); h = sum(1 for s, m in rs if s and m / s == 4)
    tot += len(rs); hits += h
    S3res[name] = dict(n_rules=len(rs), fixed=nf, orbits2=npr, ratios=[round(x, 6) for x in ratios], max_bond=[mx[0], mx[1]], max_ratio=mx[1] / mx[0], hits4=h)
    say("3  %s: %d equivariant rules, %d fixed label(s), ratios %s; maximal bonding -> n_self = %d, n_pair = %d, ratio %.3g -> Q = %.4f; rules giving 4: %d [D]" % (name, len(rs), nf, [round(x, 4) for x in ratios], mx[0], mx[1], mx[1] / mx[0], Q_of_k(mx[1] / mx[0]), h))
N = sp.symbols("N", positive=True, integer=True)
say("3x pattern: with N points, N families and N Weyl-labelled survivors per family, maximal bonding gives n_self = 1 (the doubly-own label (a,a)) and n_pair = (N^2-1)/(N-1) = N+1 per partner -> ratio %s; N = 3 -> 4 [D, inside the toy]. Look-elsewhere: %d of %d (scheme, rule) combinations give 4 (%.1f%%); needs three choices: (i) Euler-characteristic weighting with Weyl labels [C], (ii) maximal bonding [A], (iii) that cone ends bond into compact associatives at all, which the local model cannot show [U]" % (sp.factor((N ** 2 - 1) / (N - 1)), hits, tot, 100 * hits / tot))
OUT["3"] = dict(schemes=S3res, hits=hits, total=tot)

# ---------------- 4. volumes and phases ----------------
# calibrated volume = period of phi on the class; S3 equates V across pairs and across points, nothing more.
Vs = np.array([1.0, 3.0, 10.0])
k_hom = (4 * np.exp(-Vs)).tolist()
say("4a volumes: V = int phi over the class (b3 moduli). S3 equates the three pair periods and the three self periods but leaves V_pair/V_self free: equal volumes is a choice [A]. If a homology relation [pair_ab] = [cap_a] + [cap_b] held (both calibrated), V_pair = 2 V_self and k_eff = 4 e^{-V_self} = %s for V_self = %s: suppressed, Koide lost unless V_self ~ 0, outside the instanton regime [D/E]" % ([round(x, 4) for x in k_hom], Vs.tolist()))
say("4b phase: amplitude ~ e^{-V + i int C}; the C-periods on the pair and cap classes are independent axions. A CP-like reflection restricts each to {0, pi}: the relative pi is one bit chosen, not forced; the sign of the M2 one-loop determinant (Harvey-Moore, hep-th/9907026) on S^3 vs the cap is not computable without M [U]. With the homology relation, phase_pair = 2 phase_cap, so relative phase = phase_cap and pi needs phase_cap = pi [D/A]")
OUT["4"] = dict(k_hom=k_hom)

# ---------------- 5. what the models give: b/a, Q, m_tau ----------------
def mtau_from_Q(Q):
    f = lambda m3: (ME + MMU + m3) / (math.sqrt(ME) + math.sqrt(MMU) + math.sqrt(m3)) ** 2 - Q
    try: return brentq(f, MMU, 1e6)
    except ValueError: return float("nan")
table = {}
for name, kk in [("local BS (0/0)", None), ("AW arcs", 1.0), ("ends k=3 max", 1.0), ("ends k=6 max", 1.0), ("ends k=9 max (toy)", 4.0)]:
    if kk is None: table[name] = dict(k=None); continue
    Q = Q_of_k(kk); mt = mtau_from_Q(Q)
    table[name] = dict(k=kk, b_over_a=-kk - 2, Q=Q, mtau=mt, sigma=(mt - MTAU) / STAU if mt == mt else None)
mt4 = table["ends k=9 max (toy)"]["mtau"]
say("5  k, b/a, Q: AW arcs / ends k=3,6 -> k = 1, b/a = -3, Q = 1/3 (no m_tau: needs m_e = m_mu) [E]; toy k=9 maximal bonding (with equal volumes and phase pi) -> b/a = -6, Q = 2/3, m_tau = %.3f MeV vs PDG %.2f +- %.2f: %+.2f sigma -- ACCOMMODATED by the choices in 3x and 4, not forced [D/C]" % (mt4, MTAU, STAU, (mt4 - MTAU) / STAU))
OUT["5"] = table

# ---------------- 6. neutrino plan inputs (next doc) ----------------
# NuFIT 6.0 (arXiv:2410.05380, Table, NO with SK-atm): s12^2 = 0.308, s13^2 = 0.02215, dm21 = 7.49e-5, dm31 = 2.513e-3 eV^2 [I]
s12, s13, D21, D31 = 0.308, 0.02215, 7.49e-5, 2.513e-3
def masses(m1): return m1, math.sqrt(m1 ** 2 + D21), math.sqrt(m1 ** 2 + D31)
def koide_nu(m1):
    a, b, c = masses(m1); return (a + b + c) / (-math.sqrt(a) + math.sqrt(b) + math.sqrt(c)) ** 2 - 2 / 3
m1 = brentq(koide_nu, 1e-9, 2e-3); m = masses(m1)
c12, c13 = 1 - s12, 1 - s13
w = [c12 * c13, s12 * c13, s13]
mbeta = math.sqrt(sum(wi * mi ** 2 for wi, mi in zip(w, m)))
terms = [wi * mi for wi, mi in zip(w, m)]
mbb_max = sum(terms); mbb_min = max(0.0, max(terms) - (sum(terms) - max(terms)))
say("6  neutrino plan inputs (NuFIT 6.0 NO [I], Koide null with -sqrt(m1) [doc 107]): m1 = %.3f meV, m2 = %.3f, m3 = %.3f meV, sum = %.4f eV, m_beta = %.2f meV, m_bb in [%.2f, %.2f] meV over Majorana phases [D]" % (m1 * 1e3, m[1] * 1e3, m[2] * 1e3, sum(m), mbeta * 1e3, mbb_min * 1e3, mbb_max * 1e3))
OUT["6"] = dict(m1=m1, sum=sum(m), mbeta=mbeta, mbb=[mbb_min, mbb_max])

# ---------------- 7. verdict ----------------
OUT["7"] = dict(count_forced=False, volumes_forced=False, phase_forced=False, significant=False, parked=True)
say("7  verdict: local model has no compact associatives (0/0); the computable topological counts (AW arcs, unweighted or chi(S^2) ends) give ratio 1 -> Q = 1/3; ratio 4 appears only in a toy (Euler-weighted, Weyl-labelled, maximal bonding) that is 16 of 93 rules, with volumes (continuous modulus) and phase (one bit) still chosen. NOT significant; Koide thread parked [D]")
json.dump(OUT, open(os.path.join(HERE, "results_count112.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_count112.txt"), "w").write("\n".join(LOG) + "\n")
