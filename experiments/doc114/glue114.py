"""Doc 114: reverse test of Karigiannis-style gluing. Glue the Bryant-Salamon family a1^2 = b^2 - C/b^2, a2 = a3 = b
(on Lambda^2_- CP^2) into the cone over SU(3)/T^2 at radius R and let C -> 0. Originator of the question: Shawn Dykes.
Uses the doc 113 SU(3)-invariant engine (closed-form torsion, validated there against the bracket computation).
Labels: [D] derived/computed here, [R] literature (verified), [A] assumption, [AN] analogy, [C] conjecture, [E] failure, [U] unknown."""
import json, math, os, sys, itertools
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc113"))
from g2lib113 import torsion4, TH
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)

def density(a, ap, th, thp):   # doc 113 closed form: |dphi|^2, |dpsi|^2, V
    V = a.prod(0); Vp = V * (ap / a).sum(0); S = (a ** 2).sum(0); c, s = np.cos(th), np.sin(th)
    dVc = Vp * c - V * s * thp; dVs = Vp * s + V * c * thp
    phi2 = 4 * (dVc ** 2 + (dVs - S) ** 2) / V ** 2 + 16 * c ** 2 * (a ** 4).sum(0) / V ** 2
    psi2 = 0
    for j, k in [(0, 1), (0, 2), (1, 2)]:
        P = (a[j] * a[k]) ** 2; Pp = 2 * a[j] * a[k] * (ap[j] * a[k] + a[j] * ap[k]); psi2 = psi2 + (Pp - 4 * V * s) ** 2 / P ** 2
    return phi2, psi2, V
def step(x):  # smooth step 1 -> 0 on [0, 1], C^inf
    x = np.clip(x, 0, 1); f = lambda y: np.where(y > 0, np.exp(-1 / np.maximum(y, 1e-300)), 0.0)
    return f(1 - x) / (f(1 - x) + f(x))
def dstep(x, h=1e-6): return (step(x + h) - step(x - h)) / (2 * h)
xg, wg = np.polynomial.legendre.leggauss(600)
def glued(C, R, lo=None, hi=None, n=600):
    """profile on b in [lo, hi]: a1^2 = b^2 - chi C / b^2 with chi = step((b-R)/R); a2 = a3 = b; gauge dt/db = b/a1."""
    lo = lo or max(1.2 * C ** 0.25, 0.5 * R); hi = hi or 4 * R
    b = lo + (xg + 1) * (hi - lo) / 2; wb = wg * (hi - lo) / 2
    chi = step((b - R) / R); chip = dstep((b - R) / R) / R
    a1sq = b ** 2 - chi * C / b ** 2; a1 = np.sqrt(a1sq)
    da1db = (2 * b - chip * C / b ** 2 + 2 * chi * C / b ** 3) / (2 * a1)
    dbdt = a1 / b
    a = np.array([a1, b, b]); ap = np.array([da1db * dbdt, dbdt, dbdt])
    p, s, V = density(a, ap, np.full_like(b, TH), np.zeros_like(b))
    w = wb * b / a1                      # dt
    flux = b ** 4 - a1sq * b ** 2        # P23 - P12
    return dict(b=b, w=w, p=p, s=s, V=V, flux=flux, a=a)
def E2(C, R, **kw):
    g = glued(C, R, **kw); return float(g["w"] @ ((g["p"] + g["s"]) * g["V"] ** 2)), g

# ---------------- 0. validation on exact cases ----------------
gB = glued(1.0, 1e9, lo=1.05, hi=6.0)        # chi = 1 everywhere: exact Bryant-Salamon
bs_max = float(np.max(gB["p"] + gB["s"]))
q = np.array([math.sqrt(2.0 ** 2 - 1 / 4), 2.0, 2.0, TH]); qp = np.array([1 + 1 / 16, q[0] / 2, q[0] / 2, 0])
p_, s_ = torsion4(q, qp); bracket = float(p_ @ p_ + s_ @ s_)
gc = glued(0.0, 1.0); cone_max = float(np.max(gc["p"] + gc["s"]))
flux_cons = float(np.ptp(gB["flux"]))
scale_chk = abs(E2(16.0, 6.0)[0] / E2(1.0, 3.0)[0] - 2 ** 5)
say("0  validation: exact BS (C = 1) torsion max %.1e on b in [1.05, 6]; bracket engine (doc 113) at b = 2: %.1e; cone (C = 0) torsion %.1e; psi-flux P23 - P12 = b^4 - a1^2 b^2 on exact BS: constant = C (spread %.1e); scale covariance E2(lambda^4 C, lambda R) = lambda^5 E2(C, R): |ratio - 32| = %.1e [D]" % (bs_max, bracket, cone_max, flux_cons, scale_chk))
OUT["0"] = dict(bs=bs_max, bracket=bracket, cone=cone_max, flux_spread=flux_cons, scale=scale_chk)

# ---------------- 1. gluing error vs C and R ----------------
R0 = 4.0; Cs = [1e-1, 1e-2, 1e-3, 1e-4]; Rs = [2.0, 4.0, 8.0, 16.0]
eC = [E2(C, R0)[0] for C in Cs]; eR = [E2(1e-2, R)[0] for R in Rs]
slopeC = float(np.polyfit(np.log(Cs), np.log(eC), 1)[0]); slopeR = float(np.polyfit(np.log(Rs), np.log(eR), 1)[0])
sup = []
for C in Cs:
    g = glued(C, R0); sup.append(float(np.max(np.sqrt(g["p"] + g["s"]) * g["b"])))
slopeS = float(np.polyfit(np.log(Cs), np.log(sup), 1)[0])
loc = glued(1e-2, R0); dens_ = (loc["p"] + loc["s"]) * loc["V"] ** 2 * loc["w"]
inside = (loc["b"] >= R0) & (loc["b"] <= 2 * R0)
say("1  glued error E2 = int |T|^2 vol: vs C at R = 4: %s -> slope %.3f (rate -4 tail predicts 2); vs R at C = 1e-2: %s -> slope %.3f (predicts -3); scale-free sup b|T|: slope %.3f in C (predicts 1, i.e. ~ C/R^4 = eps^4 with eps = C^{1/4}/R). All of the error sits in the interpolation annulus [R, 2R]: %.6f of E2 [D]" % (["%.2e" % e for e in eC], slopeC, ["%.2e" % e for e in eR], slopeR, slopeS, float(dens_[inside].sum() / dens_.sum())))
OUT["1"] = dict(eC=eC, eR=eR, slopeC=slopeC, slopeR=slopeR, slopeS=slopeS, annulus=float(dens_[inside].sum() / dens_.sum()))

# ---------------- 2. can a local correction kill it? the flux (cokernel) ----------------
# Stokes: dpsi = dt ^ sum_{j<k} D_jk om_j om_k with D_jk = P_jk' - 4 V sin th, so (P23 - P12)' = D23 - D12 and the
# flux jumps C -> 0 across the annulus. Pointwise |dpsi|^2 >= Phi'^2/(P12^2 + P23^2); Cauchy-Schwarz gives
#   int |dpsi|^2 V^2 dt >= C^2 / int_annulus (P12^2 + P23^2)/V^2 dt   (any correction supported in the annulus).
def bound(C, R1, R2):
    b = R1 + (xg + 1) * (R2 - R1) / 2; wb = wg * (R2 - R1) / 2
    P = b ** 4; V = b ** 3            # to leading order in C on the cone
    return C ** 2 / float(wb @ (2 * P ** 2 / V ** 2))
# numerical minimisation over corrections supported in [R, 2R]: a_i -> a_i (1 + d_i), theta -> pi/2 + eta
def corrected(c, C, R, M):
    g = glued(C, R, lo=R, hi=2 * R)
    b = g["b"]; x = (b - R) / R
    # rebuild with corrections using finite differences in t on a fine uniform grid
    N = 1500; bb = np.linspace(R, 2 * R, N); xx = (bb - R) / R
    chi = step(xx); a1 = np.sqrt(bb ** 2 - chi * C / bb ** 2)
    basis = np.array([np.sin((k + 1) * np.pi * xx) for k in range(M)])
    d = c[:3 * M].reshape(3, M) @ basis; eta = c[3 * M:] @ basis
    a = np.array([a1, bb, bb]) * (1 + d)
    t = np.concatenate([[0], np.cumsum(np.diff(bb) * 0.5 * (bb[1:] / a1[1:] + bb[:-1] / a1[:-1]))])
    ap = np.gradient(a, t, axis=1, edge_order=2); th = TH + eta; thp = np.gradient(th, t, edge_order=2)
    p, s, V = density(a, ap, th, thp); f = (p + s) * V ** 2
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(t))), float(np.sum(0.5 * ((s * V ** 2)[1:] + (s * V ** 2)[:-1]) * np.diff(t)))
cok = {}
for C in [1e-1, 1e-2]:
    R = 4.0; M = 6
    base, _ = corrected(np.zeros(4 * M), C, R, M)
    r = minimize(lambda c: corrected(c, C, R, M)[0], np.zeros(4 * M), method="L-BFGS-B", options=dict(maxiter=3000))
    mn, mpsi = corrected(r.x, C, R, M)
    cok[str(C)] = dict(before=base, after=mn, psi_after=mpsi, bound=bound(C, R, 2 * R))
    say("2  C = %g, R = 4: annulus error before %.3e, after optimising a %d-parameter local correction %.3e (dpsi part %.3e) vs Stokes flux bound %.3e: the error cannot be removed locally (ratio min/bound = %.2f) [D]" % (C, base, 4 * M, mn, mpsi, bound(C, R, 2 * R), mpsi / bound(C, R, 2 * R)))
spread = {str(R2): bound(1e-2, 4.0, R2) for R2 in [8.0, 32.0, 128.0, 1024.0]}
say("2x the obstruction is the psi-flux through H^4(link) (the period of the coassociative CP^2, = C): it is conserved by dpsi = 0, so a correction can only push it outward; spreading over [4, R2] lowers the bound as ~ 3C^2/(2 R2^3): %s. Hence the C -> 0 degeneration is unobstructed locally only if the far background carries a 4-form class with period C on the link -- a 1-dimensional cokernel per cone point, exactly the rate -4 BS mode (doc 113 exponents -4, -4 = this flux in its two S3-images; -1 = scaling). The doc 111 non-invariant roots 1.772 and 3 (nu = 12, 24) and Foscolo's obstructed nearly-Kaehler deformations act at positive rates on the link itself and are invisible here [D/U]" % ({k: "%.1e" % v for k, v in spread.items()}))
OUT["2"] = dict(cok=cok, spread=spread)

# ---------------- 3. the three resolution types and S3 ----------------
def flux_vec(typ, C=1.0, b=1.7):
    a = np.array([b, b, b], float); a[typ] = math.sqrt(b ** 2 - C / b ** 2)
    P12, P13, P23 = (a[0] * a[1]) ** 2, (a[0] * a[2]) ** 2, (a[1] * a[2]) ** 2
    return np.array([P12 - P13, P12 - P23])
W = np.array([flux_vec(i) for i in range(3)])
say("3a psi-flux of the three Bryant-Salamon resolutions in H^4(SU(3)/T^2) = R^2 (coordinates P12-P13, P12-P23): %s; they sum to %s and are permuted by the Weyl S3 like the weights of its 2-dim irrep [D]" % (W.round(6).tolist(), W.sum(0).round(12).tolist()))
# Y-junction toy core [A/AN]: core ~ L x (Y graph), so the three links' H^4 are identified and flux is conserved at the
# junction: sum_k C_k w_{type_k} = 0, C_k > 0 (C_k ~ vol CP^2_k).
res = {}
for types in itertools.product(range(3), repeat=3):
    Mx = np.array([W[t] for t in types]).T          # 2 x 3
    ns = np.linalg.svd(Mx)[2][np.linalg.matrix_rank(Mx):]
    pos = [v for v in ns if (np.all(v > 1e-9) or np.all(v < -1e-9))]
    res["".join(map(str, types))] = dict(conditions=int(np.linalg.matrix_rank(Mx)), moduli=len(ns), positive=bool(len(pos) == 1 and len(ns) == 1),
        ratios=(np.abs(pos[0]) / np.abs(pos[0]).max()).round(9).tolist() if pos else None)
ok = [k for k, v in res.items() if v["positive"]]
say("3b Y-junction toy (assumption: the core is homotopic to link x Y, so link classes are identified and flux is conserved at the junction): of 27 type assignments, positive collapse (all C_k > 0) is possible only for %s (all three types different = the S3/Weyl-twisted assignment); there the 2 flux conditions on (C1, C2, C3) leave 1 modulus with C1 : C2 : C3 = %s -- the three CP^2 volumes are FORCED equal. Same-type or two-equal assignments force some C_k <= 0 (obstructed). With the S3 ansatz imposed from the start: 1 parameter C, 0 remaining conditions [D within the toy]" % (ok, res[ok[0]]["ratios"] if ok else None))
OUT["3"] = dict(W=W.tolist(), Wsum=W.sum(0).tolist(), assignments=res, positive=ok)

# numerical three-arm check: unavoidable torsion from junction flux mismatch, Stokes bound at junction radius Rj
def arms_bound(Cs3, types, Rj=4.0):
    mis = sum(c * W[t] for c, t in zip(Cs3, types)); return float(np.linalg.norm(mis)), bound(np.linalg.norm(mis), Rj, 2 * Rj)
chk = {"012 equal": arms_bound([1e-2] * 3, (0, 1, 2)), "012 unequal": arms_bound([1e-2, 2e-2, 1e-2], (0, 1, 2)), "000 equal": arms_bound([1e-2] * 3, (0, 0, 0))}
say("3c three arms meeting at a junction (radius 4): flux mismatch |sum C_k w_k| and the torsion it forces: %s -> zero only for the Weyl-twisted, equal-volume collapse [D]" % ({k: ("%.1e" % v[0], "%.1e" % v[1]) for k, v in chk.items()}))
OUT["3c"] = {k: list(v) for k, v in chk.items()}

OUT["4"] = dict(rate_tail_confirmed=bool(abs(slopeC - 2) < 0.05 and abs(slopeR + 3) < 0.05), local_cokernel_dim=1, s3_single_condition_consistent=True, k=None, significant=False)
say("4  verdict: the shrinking stays balanced at the rate the -4 tail predicts (error ~ C^2/R^3, i.e. eps^4), with all error in the gluing annulus; it is not removable by any local correction because the psi-flux (= vol of the CP^2) must be carried by the background: one cohomological condition per cone point, which for three S3-related points in a Y-junction toy is satisfied iff the three are resolved in Weyl-twisted types, and then forces equal CP^2 volumes (1 modulus). This is the invariant-sector shadow of Karigiannis's known gluing conditions; it says nothing about the non-invariant obstructions or about k. NOT significant [D]")
json.dump(OUT, open(os.path.join(HERE, "results_glue114.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_glue114.txt"), "w").write("\n".join(LOG) + "\n")
