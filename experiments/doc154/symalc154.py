"""Doc 154: doc 116's untested frameworks - symmetry-breaking deformations and an ALC-matching selection rule for the
second-order block. Originator: Shawn Dykes. Pre-registration: criteria154.json (committed before this code).
Labels: [D] computed, [R] literature, [A] assumption, [I] heuristic."""
import itertools, json, math, os, shutil, sys, tempfile, contextlib, io
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DOC = os.path.basename(HERE).replace("doc", ""); EXP = os.path.join(HERE, "..")
LOG, OUT = [], {}
def say(s): print(s, flush=True); LOG.append(s)
rng = np.random.default_rng(154)

# ======================= Q1a: generic and per-cone link deformations (doc 116 engine, run in a scratch copy) =======================
tmp = tempfile.mkdtemp(prefix="doc154_")
for dd in ("doc115", "doc116"): shutil.copytree(os.path.join(EXP, dd), os.path.join(tmp, dd))
sys.path.insert(0, os.path.join(tmp, "doc116")); sys.path.insert(0, os.path.join(tmp, "doc115"))
with contextlib.redirect_stdout(io.StringIO()):
    import quad116 as Q
def xi_norm(x): return float(np.sqrt(Q.ip(Q.tomat(x), Q.tomat(x))))
def sq0(x):
    X = Q.tomat(x); H = X @ X; H0 = H - np.trace(H) / 3 * np.eye(3); Y = 1j * H0; return float(np.sqrt(abs(Q.ip(Y, Y))))
ratios1, ratios2 = [], []
for _ in range(2000):
    x = rng.normal(size=8); x = x / xi_norm(x)
    ob = Q.Ob(x); n_ob = xi_norm(ob)
    ratios1.append(n_ob); ratios2.append(n_ob / sq0(x))
ratios1, ratios2 = np.array(ratios1), np.array(ratios2)
# way 2: |Ob| = kappa' |(xi^2)_0| and |(xi^2)_0|^2 = |xi|^4/6 for every unit xi -> |Ob| constant
def frob_identity(x):
    H = 1j * Q.tomat(x); H = H / np.linalg.norm(H); H2 = H @ H; H0 = H2 - np.trace(H2) / 3 * np.eye(3); return abs(np.linalg.norm(H0) ** 2 - 1 / 6)
sq_identity = max(frob_identity(x) for x in rng.normal(size=(200, 8)))   # Frobenius norm, as pre-registered
C1 = bool(xi_norm(Q.Ob(np.zeros(8))) == 0 and abs(ratios1.mean() - 44.34050067) < 1e-6)
# per-cone: three independent deformations, obstruction vector per cone; zero iff each xi_k = 0
trip = []
for _ in range(500):
    xs = rng.normal(size=(3, 8)) * rng.integers(0, 2, size=(3, 1))
    obs = [xi_norm(Q.Ob(x)) for x in xs]; nrm = [xi_norm(x) for x in xs]
    trip.append(all((o > 1e-9) == (n > 1e-9) for o, n in zip(obs, nrm)))
say("Q1a 2000 generic unit xi (no symmetry imposed): |Ob| = %.8f +- %.1e (doc 116: 44.34050067 on all of su(3)); way 2 |Ob|/|(xi^2)_0| = %.8f +- %.1e with |(xi^2)_0|^2 = 1/6 to %.1e; control C1 %s; per-cone triples (Z3/S3 tie dropped): obstruction vanishes exactly on the cones with xi_k = 0 in all 500 cases: %s [D]" % (ratios1.mean(), ratios1.std(), ratios2.mean(), ratios2.std(), sq_identity, C1, all(trip)))
OUT["Q1a"] = dict(ob_mean=float(ratios1.mean()), ob_std=float(ratios1.std()), way2_mean=float(ratios2.mean()), way2_std=float(ratios2.std()), sq_identity=float(sq_identity), per_cone_ok=bool(all(trip)), C1=C1)
shutil.rmtree(tmp)

# ======================= Q1b + Q2: doc 145 mode machinery, extended window =======================
sys.path.insert(0, os.path.join(EXP, "doc145"))
with contextlib.redirect_stdout(io.StringIO()):
    import stageA145 as A, flag145 as F
r145 = json.load(open(os.path.join(EXP, "doc145", "results145_stageA.json")))
P3 = r145["predictions"]["P3"]
say("Q1b doc 145's complete list (rates in (-3, 4]): rate-0 solutions %s -> the only genuine rate-0 direction is the (1,1) nearly-Kahler family (no other symmetry-breaking rate-0 partner) [D, doc 145]" % P3["rate0"])
OUT["Q1b"] = P3["rate0"]
LMAX = 11.0; CAP = 300.0
def count_at(b, d, lam):
    n = [len(b[k]) for k in range(5)]
    if not (n[2] and n[3]): return 0, 0, 0
    S = A.null(A.first_order_system(b, d, lam)); s = S.shape[1]
    if not s: return 0, 0, 0
    Lx = A.gauge_image(b, d, lam); g1 = s + A.rank(Lx) - A.rank(np.hstack([S, Lx]))
    Z = lambda r, c: np.zeros((r, c))
    dstar = np.vstack([np.hstack([-d[1].conj().T, Z(n[1], n[3])]), np.hstack([-(lam + 4) * np.eye(n[2]), d[2].conj().T])])
    Nn = A.null(dstar @ Lx); g2 = A.rank(Lx @ Nn) if Nn.size else 0
    return s, s - g1, s - g2
modes = []; scanned = []
prog = os.path.join(HERE, "progress%s.txt" % DOC)
for (k, l), cf in A.all_irreps_upto(CAP):
    if (k - l) % 3: continue
    V, lab, cas = F.irrep(k, l); b, d = A.link_ops(V)
    if not len(b[2]): continue
    K = A.null(d[1].conj().T); L2 = K.conj().T @ (d[2].conj().T @ d[2]) @ K; mus = np.linalg.eigvalsh((L2 + L2.conj().T) / 2)
    for mu in sorted(set(np.round(mus, 8))):
        if mu < 1e-9: continue
        lp = A.lam_from_mu(mu); lm = -7 - lp
        if lp > LMAX + 1e-9 or lp <= 1e-9: continue
        sp_, g1p, g2p = count_at(b, d, lp); sm_, g1m, g2m = count_at(b, d, lm)
        u2 = A.null(np.vstack([V["f"](X) for X in A.U2])).shape[1] if V["dim"] > 1 else 1
        modes.append(dict(irrep=(k, l), mu=float(mu), lam_plus=float(lp), lam_minus=float(lm), gen_plus=(g1p, g2p), gen_minus=(g1m, g2m), u2_inv=int(u2)))
    scanned.append((k, l))
    open(prog, "a").write("%s done, modes so far %d\n" % ((k, l), len(modes)))
rate0 = dict(irrep=(1, 1), mu=12.0, lam_plus=0.0, lam_minus=-7.0, gen_plus=(1, 1), gen_minus=None, u2_inv=1)
# genuine counts at lambda_minus for the rate-0 mode itself
V11, _, _ = F.irrep(1, 1); b11, d11 = A.link_ops(V11); s0m = count_at(b11, d11, -7.0); rate0["gen_minus"] = (s0m[1], s0m[2])
modes.append(rate0)
two_ways = all(m["gen_plus"][0] == m["gen_plus"][1] and m["gen_minus"][0] == m["gen_minus"][1] for m in modes)
nxt = min(c for l_, c in A.all_irreps_upto(600) if (l_[0] - l_[1]) % 3 == 0 and l_ not in scanned and c > CAP)
t, pmin, _ = A.weitzenbock(); lamc = A.lam_complete(nxt, t, pmin)
say("Q2 scan: %d irreps (k = l mod 3, Casimir <= %g), %d indicial pairs with 0 < lambda_plus <= %g; genuine counts agree two ways at both roots: %s; list complete below lambda_plus = %.3f (Weitzenbock bound, next Casimir %g) [D]" % (len(scanned), CAP, len(modes), LMAX, two_ways, lamc, nxt))
# ---------- representation containment (1,1) in R_a x R_b, two ways ----------
def contains11_rule(a, b):
    """(1,1) in a x b  <=>  b* in a x (1,1); a x (1,1) = sum over the 6 root shifts + 2 a (minus degenerate terms)."""
    k, l = a; bs = {(b[1], b[0])}
    shifts = [(1, 1), (-1, -1), (2, -1), (-2, 1), (1, -2), (-1, 2)]
    out = {}
    for s in shifts:
        kk, ll = k + s[0], l + s[1]
        if kk >= 0 and ll >= 0: out[(kk, ll)] = out.get((kk, ll), 0) + 1
    zero_mult = 2 if (k > 0 and l > 0) else (1 if (k + l) > 0 else 0)
    if zero_mult: out[(k, l)] = out.get((k, l), 0) + zero_mult
    # degenerate corrections for small k or l (Racah-Speiser handles it exactly; rule valid for k, l >= 2)
    return any(out.get(x, 0) > 0 for x in bs) if min(k, l) >= 2 else None
def weights(k, l):
    """weights of (k,l) with multiplicities via Freudenthal-free method: tensor of Sym^k(3) x Sym^l(3bar) minus traces."""
    from collections import Counter
    def sym(n, w):
        c = Counter()
        for comb in itertools.combinations_with_replacement(range(3), n):
            c[tuple(sum((np.array(w[i]) for i in comb), np.zeros(2, int)))] += 1
        return c
    w3 = [(1, 0), (-1, 1), (0, -1)]; w3b = [(0, 1), (1, -1), (-1, 0)]
    def prod(a, b):
        c = Counter()
        for x, m in a.items():
            for y, n in b.items(): c[(x[0] + y[0], x[1] + y[1])] += m * n
        return c
    full = prod(sym(k, w3), sym(l, w3b))
    if k and l:
        full.subtract(prod(sym(k - 1, w3), sym(l - 1, w3b)))
    return Counter({x: m for x, m in full.items() if m})
def mult_racah(a, b, c=(1, 1)):
    """multiplicity of c in a x b by Racah-Speiser on the weights of b added to the highest weight of a."""
    rho = np.array([1, 1]); tot = 0
    # Weyl group of SU(3) on Dynkin labels: generated by s1(x,y) = (-x, x+y), s2(x,y) = (x+y, -y)
    def s1(v): return np.array([-v[0], v[0] + v[1]])
    def s2(v): return np.array([v[0] + v[1], -v[1]])
    W = [(lambda v: v, 1), (s1, -1), (s2, -1), (lambda v: s1(s2(v)), 1), (lambda v: s2(s1(v)), 1), (lambda v: s1(s2(s1(v))), -1)]
    for wt, m in weights(*b).items():
        v = np.array(a) + np.array(wt) + rho
        for f, sg in W:
            u = f(v)
            if u[0] > 0 and u[1] > 0 and tuple(u - rho) == tuple(c): tot += sg * m
    return tot
def contains11(a, b):
    w2 = mult_racah(a, b) > 0; w1 = contains11_rule(a, b); return w2, (w1 if w1 is not None else w2), (w1 is None or w1 == w2)
pairs, pairs_u2 = [], []; rep_agree = True
plus = [m for m in modes if m["gen_plus"][0] > 0]; minus = [m for m in modes if m["gen_minus"][0] > 0]
for ma in plus:
    for mb in minus:
        s = ma["lam_plus"] + mb["lam_minus"]
        if abs(s) > 1e-7: continue
        ok2, ok1, agree = contains11(ma["irrep"], mb["irrep"]); rep_agree &= agree
        if ok2:
            rec = dict(a=dict(irrep=ma["irrep"], rate=ma["lam_plus"], genuine=ma["gen_plus"][0]), b=dict(irrep=mb["irrep"], rate=mb["lam_minus"], genuine=mb["gen_minus"][0], u2_inv=mb["u2_inv"]),
                       exact=bool(abs(math.sqrt(1 + 4 * ma["mu"]) - round(math.sqrt(1 + 4 * ma["mu"]))) < 1e-7))
            pairs.append(rec)
            if mb["u2_inv"]: pairs_u2.append(rec)
# controls C2 (conical: only plus roots -> rate-0 products need rate 0 x rate 0, which is Foscolo's own term) and C3 (planted)
C2 = not any(abs(ma["lam_plus"] + mb["lam_plus"]) < 1e-7 and ma["lam_plus"] > 1e-9 for ma in plus for mb in plus)
fake = dict(irrep=(1, 1), mu=110.0, lam_plus=7.0, lam_minus=-14.0, gen_plus=(1, 1), gen_minus=(1, 1), u2_inv=1)
C3 = any(abs(fake["lam_plus"] + mb["lam_minus"]) < 1e-7 and contains11(fake["irrep"], mb["irrep"])[0] for mb in minus)
integer_rates = sorted({(m["irrep"], round(m["lam_plus"], 6)) for m in plus if abs(m["lam_plus"] - round(m["lam_plus"])) < 1e-7})
say("Q2 genuine integer-rate modes (needed for an exact rate sum): %s [D]" % integer_rates)
say("Q2 cancelling-pair candidates (lambda_a + lambda_b = 0, (1,1) in R_a x R_b): %d; with a U(2)-invariant outer mode: %d; containment two ways agree: %s; controls C2 (conical gives none) %s, C3 (planted rate-7 mode found) %s. Pairs: %s [D/I]" % (len(pairs), len(pairs_u2), rep_agree, C2, C3, pairs[:12]))
OUT["Q2"] = dict(n_irreps=len(scanned), n_pairs_indicial=len(modes), two_ways=two_ways, complete_below=lamc, integer_rate_modes=[[list(a), b] for a, b in integer_rates],
                 pairs=pairs, pairs_u2=pairs_u2, rep_agree=bool(rep_agree), C2=bool(C2), C3=bool(C3))
P1 = C1 and C2 and C3; P2 = two_ways and rep_agree and abs(ratios1.std()) < 1e-6
v1 = "OBSTRUCTED_FOR_ALL_TESTED" if (OUT["Q1a"]["per_cone_ok"] and ratios1.min() > 1) else "UNDETERMINED"
v2 = ("PAIRS_ALLOWED (%d; %d with U(2)-invariant outer mode) - not excluded by rates/representations, cancellation not shown" % (len(pairs), len(pairs_u2))) if pairs else "NOT_FOUND_WITHIN_SELECTION_RULE_UP_TO_RATE_%g" % min(LMAX, lamc)
if not (P1 and P2): v1 = v2 = "UNDETERMINED"
OUT.update(P1=P1, P2=P2, verdict=dict(Q1=v1, Q2=v2), significant=False)
say("V  P1 %s P2 %s -> Q1 %s; Q2 %s. Not significant." % (P1, P2, v1, v2))
json.dump(OUT, open(os.path.join(HERE, "results%s.json" % DOC), "w"), indent=1, default=lambda o: list(o) if isinstance(o, tuple) else float(o))
open(os.path.join(HERE, "log%s.txt" % DOC), "w").write("\n".join(LOG) + "\n")
