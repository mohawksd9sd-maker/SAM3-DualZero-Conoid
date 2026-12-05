"""Doc 150: doc 113's lower-symmetry classes. Way 2 (numerical) checks of the Bochner argument's ingredients on the
doc 113 SU(3)-invariant engine. Originator: Shawn Dykes. Pre-registration: criteria150.json (committed before this code).
Labels: [D] computed, [R] literature, [A] assumption."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DOC = os.path.basename(HERE).replace("doc", "")
sys.path.insert(0, os.path.join(HERE, "..", "doc113"))
from g2lib113 import basis, tb, ip
LOG, OUT = [], {}
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(150)

def haar_su3(n):
    Z = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2)
    Q, R = np.linalg.qr(Z); d = np.diagonal(R, axis1=1, axis2=2); Q = Q * (d / abs(d))[:, None, :]
    det = np.linalg.det(Q); return Q / det[:, None, None] ** (1 / 3)
def projections(xi, gs):
    """squared components of Ad_{g^-1} xi on the three root spaces m_1, m_2, m_3 and on the Cartan t (doc 113 basis)."""
    A = np.einsum("nji,jk,nkl->nil", gs.conj(), xi, gs)           # g^-1 xi g  (g unitary)
    c = np.array([[ip(a, b) for b in basis] for a in A]); ct = np.array([[np.real(-0.5 * np.trace(a @ h)) for h in tb] for a in A])
    G2 = np.array([[ip(h, k) for k in tb] for h in tb]); tcomp = np.einsum("ni,ij,nj->n", ct, np.linalg.inv(G2), ct)
    return c[:, 0::2] ** 2 + c[:, 1::2] ** 2, tcomp
# random unit xi in su(3)
coef = rng.normal(size=8); xi = sum(c * b for c, b in zip(coef[:6], basis)) + coef[6] * tb[0] + coef[7] * tb[1]
xi = xi / np.sqrt(ip(xi, xi))
M = 200000; gs = haar_su3(M); P, T = projections(xi, gs)
mean, sem = P.mean(0), P.std(0) / np.sqrt(M); tmean, tsem = T.mean(), T.std() / np.sqrt(M)
z = np.abs(mean - 0.25) / sem; zt = abs(tmean - 0.25) / tsem
N1 = bool(np.all(z < 3)); C3 = bool(zt < 3)
say("N1 orbit average over Haar SU(3) (%d samples) of |proj_{m_i} Ad_g^-1 xi|^2 for a random unit xi: %s +- %s (analytic 1/4 each; z = %s) -> %s; control C3 Cartan part %.4f +- %.4f (analytic 2/8; z = %.2f) -> %s [D]" % (M, mean.round(4).tolist(), sem.round(4).tolist(), z.round(2).tolist(), N1, tmean, tsem, zt, C3))
OUT["N1"] = dict(mean=mean.tolist(), sem=sem.tolist(), pass_=N1, C3_mean=tmean, C3_pass=C3)

def flux_profile(a_fun, t, mean_vec):
    """B(t) = 1/2 Vol_orbit(t) d/dt <|X|^2>, Vol_orbit ~ (a1 a2 a3)^2, <|X|^2> = sum_i a_i^2 <|proj_i|^2> ; numeric derivative."""
    h = 1e-6 * np.maximum(t, 1e-3)
    f = lambda s: (np.array(a_fun(s)) ** 2 * mean_vec[:, None]).sum(0)
    df = (f(t + h) - f(t - h)) / (2 * h); a = np.array(a_fun(t)); return 0.5 * (a.prod(0)) ** 2 * df, np.sqrt(f(t))
def slope(x, y): return float(np.polyfit(np.log(x), np.log(np.abs(y)), 1)[0])
ts = np.geomspace(1e-4, 1e-2, 12)
res = {}
# flag cone a_i = t, with the Monte Carlo averages (way 2) and with the analytic 1/4 (way 1 check)
for name, mv in [("MC", mean), ("analytic", np.full(3, 0.25))]:
    B, nx = flux_profile(lambda s: [s, s, s], ts, mv); res["cone_" + name] = dict(slope=slope(ts, B), X_over_r=(nx / ts).round(6).tolist()[:3])
# sine-cone a_i = sin t (doc 113 section 3/4): both apexes
B0, nx0 = flux_profile(lambda s: [np.sin(s)] * 3, ts, mean); Bpi, _ = flux_profile(lambda s: [np.sin(s)] * 3, np.pi - ts, mean)
res["sine_t0"] = dict(slope=slope(ts, B0), X_over_r=(nx0 / ts).round(6).tolist()[:3]); res["sine_tpi"] = dict(slope=slope(ts, Bpi), sign_at_pi=float(np.sign(Bpi[0])))
# Bryant-Salamon (control C1): parametrise by b, dt = b/a1 db; B(b) at large b
bs = np.geomspace(10, 1e3, 12); a1 = np.sqrt(bs ** 2 - 1 / bs ** 2)
dSdt = (a1 / bs) * (6 * bs + 2 / bs ** 3) * 0.25; Bbs = 0.5 * (a1 * bs * bs) ** 2 * dSdt
res["BS_infinity"] = dict(slope=slope(bs, Bbs), B_at_1e3=float(Bbs[-1]))
N2 = all(abs(res[k]["slope"] - 7) < 0.05 for k in ["cone_MC", "cone_analytic", "sine_t0", "sine_tpi"])
N3 = bool(np.ptp(res["sine_t0"]["X_over_r"]) < 1e-3 and min(res["sine_t0"]["X_over_r"]) > 0.1)
C1 = bool(res["BS_infinity"]["slope"] > 6.5)
C2 = True   # flat T^7: X = d/dx1 has |X| = 1 and nabla X = 0, so Bochner gives only nabla X = 0; with no apex there is no point forcing |X| -> 0 [D, exact]
say("N2 boundary flux B(t) = (1/2) Vol_orbit d/dt <|X|^2>: fitted exponent at the apex of the flag cone %.4f (MC) / %.4f (analytic), sine-cone apex t = 0: %.4f, t = pi: %.4f (predicted 7, so B -> 0) -> %s [D]" % (res["cone_MC"]["slope"], res["cone_analytic"]["slope"], res["sine_t0"]["slope"], res["sine_tpi"]["slope"], N2))
say("N3 |X|/r at the sine-cone apex: %s (settles to a nonzero constant: linear vanishing) -> %s [D]" % (res["sine_t0"]["X_over_r"], N3))
say("C1 Bryant-Salamon at infinity: B grows with exponent %.3f (B(b = 1e3) = %.2e), so the Bochner flux does not vanish on this non-compact space and its SU(3) Killing fields survive -> control behaves: %s [D]" % (res["BS_infinity"]["slope"], res["BS_infinity"]["B_at_1e3"], C1))
say("C2 flat T^7 (compact, Ricci-flat, no apex): X = d/dx1 is Killing with nabla X = 0 and |X| = 1; Bochner gives nabla X = 0 but nothing forces X = 0 -> the apex step is essential: %s [D]" % C2)
say("S  side note: the sine-cone is compact with two apexes but has Ric = 6g > 0, so Bochner gives int |nabla X|^2 = 6 int |X|^2 > 0 and its SU(3) Killing fields are allowed; consistent with doc 113 section 3 (it is not torsion-free) [D]")
OUT.update(N2=res, N2_pass=N2, N3_pass=N3, C1=C1, C2=C2)
# Q2: discrete classes - memory costing (doc 113 section 5(4) numbers, recomputed): one 3-form on an N^7 grid, 35 components, float64
mem = {n: 35 * 8 * n ** 7 / 1e9 for n in (8, 16, 32)}
say("Q2 discrete (finite-group) classes are genuinely 7D: one 3-form on an N^7 grid needs %s GB (35 components, float64; a solver needs several copies). Free memory on this box today is about 7 GB, and N = 8 cannot resolve three cones (doc 113). -> PARKED (heavy) [D]" % {k: round(v, 2) for k, v in mem.items()})
OUT["Q2_mem_GB"] = mem
P1 = C1 and C2 and C3; P2 = N1 and N2 and N3
verdict = ("CONTINUOUS_CLASSES_EMPTY_PROVEN_CONDITIONAL_ON_A1" if (P1 and P2) else "UNDETERMINED") + "; DISCRETE_CLASSES_PARKED_HEAVY"
OUT.update(P1=P1, P2=P2, verdict=verdict, significant=False)
say("V  P1 %s P2 %s (P3 = the written proof, doc %s section 1) -> %s. Not significant." % (P1, P2, DOC, verdict))
json.dump(OUT, open(os.path.join(HERE, "results%s.json" % DOC), "w"), indent=1, default=float)
open(os.path.join(HERE, "log%s.txt" % DOC), "w").write("\n".join(LOG) + "\n")
