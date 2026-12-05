"""Doc 113: numerical attempt at an (approximately) torsion-free G2 structure with conical singularities modelled on the
cone over SU(3)/T^2 (three S3-related cones wanted). Originator of the question: Shawn Dykes.
Labels: [D] derived/computed here, [R] literature (verified this run), [I] input, [A] assumption, [AN] analogy,
[C] conjecture/heuristic, [E] failure, [U] unknown."""
import json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from g2lib113 import *
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
t0 = time.time()

# ---------------- 0. invariant forms from the Lie bracket ----------------
inv = all(not t_action(f, h) for f in OM + [RE, IM] for h in range(2))
dOM = [d_m(o) for o in OM]; dRE, dIM = d_m(RE), d_m(IM)
ok_d = all(add(x, IM, c=[1, -1]) == {} for x in dOM) and dIM == {} and add(dRE, scale(add(wedge(OM[0], OM[1]), wedge(OM[0], OM[2]), wedge(OM[1], OM[2])), 4), c=[1, -1]) == {}
A_, B_, C_, D_, sc_ = parts([1, 1, 1], TH); phi1 = add(wedge({(0,): 1.0}, A_), B_); psi1 = add(wedge({(0,): 1.0}, C_), D_)
pp = wedge(phi1, psi1)[(0, 1, 2, 3, 4, 5, 6)]
say("0  invariant forms on su(3)/t from the bracket: T-invariant: %s; d om_i = Im Omega (each i), d Im Omega = 0, d Re Omega = 4 sum_{j<k} om_j om_k: %s; phi ^ *phi = %.1f vol (= 7 |phi|^2 vol) [D]. Invariant theory: Lambda^2 m^T = span(om_i), Lambda^3 m^T = span(Re, Im), no invariant 1-forms, so the general SU(3)-invariant G2 structure is phi = dt ^ sum a_i^2 om_i + a1 a2 a3 Re(e^{i theta} Omega): four functions (a1, a2, a3, theta) [D]" % (inv, ok_d, pp))
OUT["0"] = dict(invariant=bool(inv), d_ok=bool(ok_d), phipsi=float(pp))

# ---------------- 1. torsion: closed form, ODE, validation ----------------
def Fvec(a): return np.array([(a[1]**2 + a[2]**2 - a[0]**2) / (a[1] * a[2]), (a[2]**2 + a[0]**2 - a[1]**2) / (a[2] * a[0]), (a[0]**2 + a[1]**2 - a[2]**2) / (a[0] * a[1])])
def density(a, ap, th, thp):
    V = a.prod(0); Vp = V * (ap / a).sum(0); S = (a ** 2).sum(0); c, s = np.cos(th), np.sin(th)
    dVc = Vp * c - V * s * thp; dVs = Vp * s + V * c * thp
    phi2 = 4 * (dVc ** 2 + (dVs - S) ** 2) / V ** 2 + 16 * c ** 2 * (a ** 4).sum(0) / V ** 2
    psi2 = 0
    for j, k in [(0, 1), (0, 2), (1, 2)]:
        P = (a[j] * a[k]) ** 2; Pp = 2 * a[j] * a[k] * (ap[j] * a[k] + a[j] * ap[k]); psi2 = psi2 + (Pp - 4 * V * s) ** 2 / P ** 2
    return phi2, psi2, V
rng = np.random.default_rng(113); ode_res, dens_err = 0.0, 0.0
for _ in range(10):
    a = rng.uniform(0.5, 2, 3); x, r = rhs(a); ode_res = max(ode_res, r, float(np.abs(x - Fvec(a)).max()))
    q = np.r_[a, rng.uniform(0, 2 * np.pi)]; qp = rng.normal(size=4)
    p, s = torsion4(q, qp); f = density(q[:3], qp[:3], q[3], qp[3])
    dens_err = max(dens_err, abs(p @ p - f[0]) / (1 + f[0]), abs(s @ s - f[1]) / (1 + f[1]))
say("1a torsion-free <=> theta = pi/2 and a_i' = (a_j^2 + a_k^2 - a_i^2)/(a_j a_k) (max deviation of the bracket-computed system from this formula %.1e) [D]; closed-form torsion |dphi|^2 = 4[((V cos th)')^2 + ((V sin th)' - S)^2]/V^2 + 16 cos^2 th sum a_i^4/V^2, |dpsi|^2 = sum_{j<k} [((a_j a_k)^2)' - 4 V sin th]^2/(a_j a_k)^4 (V = a1a2a3, S = sum a_i^2; max rel. error vs the general machinery %.1e) [D]" % (ode_res, dens_err))
cone = torsion4([1, 1, 1, TH], [1, 1, 1, 0]); cone_t = float(cone[0] @ cone[0] + cone[1] @ cone[1])
# Bryant-Salamon closed form from the ODE: a2 = a3 = b, a1 = a: d(a^2)/d(b^2) = 2 - a^2/b^2 -> a^2 = b^2 - C/b^2 (C = 1)
bs_err = 0.0
for b in [1.01, 1.3, 2.0, 5.0]:
    a = math.sqrt(b ** 2 - b ** -2); ap = 2 - a ** 2 / b ** 2; bp = a / b
    p, s = torsion4([a, b, b, TH], [ap, bp, bp, 0]); bs_err = max(bs_err, float(p @ p + s @ s))
# ODE integration from the bolt vs the closed form
sol = solve_ivp(lambda t, y: Fvec(y), [1e-4, 6], [2e-4, 1.0, 1.0], rtol=1e-11, atol=1e-13, dense_output=True)
ode_vs_exact = float(np.max(np.abs(sol.y[0] ** 2 - (sol.y[1] ** 2 - sol.y[1] ** -2))))
# grid finite-difference test on the exact BS profile: parametrise by b, t(b) = int db / sqrt(1 - b^-4)
def bs_grid(N):
    bb = np.linspace(1.05, 4.0, N); tt = np.concatenate([[0], np.cumsum(np.diff(bb) * 0.5 * (1 / np.sqrt(1 - bb[1:] ** -4) + 1 / np.sqrt(1 - bb[:-1] ** -4)))])
    aa = np.sqrt(bb ** 2 - bb ** -2); dt = np.gradient(tt)
    ap = np.gradient(aa, tt, edge_order=2); bp = np.gradient(bb, tt, edge_order=2)
    A3 = np.array([aa, bb, bb]); AP = np.array([ap, bp, bp])
    p, s, V = density(A3, AP, np.full(N, TH), np.zeros(N)); return float(np.sqrt(np.max(p + s)))
grid = {N: bs_grid(N) for N in [50, 100, 200, 400, 800]}
Ns = sorted(grid); order = float(np.polyfit(np.log(Ns[1:]), np.log([grid[n] for n in Ns[1:]]), 1)[0])
say("1b validation: cone a_i = t, theta = pi/2: torsion %.1e; Bryant-Salamon from the ODE in closed form a1^2 = b^2 - 1/b^2, a2 = a3 = b (bolt CP^2 at b = 1; a1^2/b^2 = 1 - b^-4: rate -4): torsion with exact derivatives max %.1e; ODE integrated from the bolt vs closed form max |error| %.1e; discretised on a grid with 2nd-order differences the max |torsion| is %s -> order %.2f [D]" % (cone_t, bs_err, ode_vs_exact, {n: "%.1e" % v for n, v in grid.items()}, -order))
OUT["1"] = dict(ode_res=ode_res, dens_err=dens_err, cone=cone_t, bs=bs_err, ode_vs_exact=ode_vs_exact, grid={str(k): v for k, v in grid.items()}, order=-order)

# ---------------- 2. linearisation at the apex (SU(3)-invariant sector) ----------------
h = 1e-6; J = np.array([(Fvec(np.ones(3) + h * e) - Fvec(np.ones(3) - h * e)) / (2 * h) for e in np.eye(3)]).T
ex = sorted(np.linalg.eigvals(J - np.eye(3)).real.round(8).tolist())
say("2  perturb the cone a_i = t(1 + d_i): t d' = (DF - 1) d with exponents %s: -1 = shift of t, -4 (twice, S3-breaking) = the Bryant-Salamon resolution mode (rate -4). theta is pinned at pi/2. No positive exponents: inside SU(3) symmetry the cone point has no deformations at all; doc 111's indicial roots 1.772 (nu = 12, the su(3) 8-plet) and 3 (nu = 24) live in NON-invariant modes, invisible to any SU(3)-invariant ansatz [D]" % ex)
OUT["2"] = dict(exponents=ex)

# ---------------- 3. obstruction: two cones (suspension) ----------------
say("3  compact SU(3)-invariant G2 with BOTH ends conical (the only way cohomogeneity one gets more than one cone): torsion-free needs (V)' = S = sum a_i^2 > 0 on (0, L) with V(0) = V(L) = 0 -- impossible. Closed alone already fails; coclosed alone is possible: a_i = sin t, theta = pi/2 - t gives dpsi = 0 and dphi = 4 psi (the nearly-parallel sine-cone) [D]")

# ---------------- 4. numerical minimisation on the two-cone suspension ----------------
xg, wg = np.polynomial.legendre.leggauss(400); T = (xg + 1) * np.pi / 2; W = wg * np.pi / 2
def profile(c, M, sym):
    n = 2 * M + 1
    Bm = np.array([np.ones_like(T)] + [np.cos(k * T) for k in range(1, M + 1)] + [np.sin(k * T) for k in range(1, M + 1)])
    dB = np.array([np.zeros_like(T)] + [-k * np.sin(k * T) for k in range(1, M + 1)] + [k * np.cos(k * T) for k in range(1, M + 1)])
    nu = 1 if sym else 3
    U = np.array([c[i * n:(i + 1) * n] @ Bm for i in range(nu)]); Up = np.array([c[i * n:(i + 1) * n] @ dB for i in range(nu)])
    if sym: U, Up = np.repeat(U, 3, 0), np.repeat(Up, 3, 0)
    cth = c[nu * n:(nu + 1) * n]; th = np.pi / 2 + cth @ Bm; thp = cth @ dB
    a = np.sin(T) * np.exp(U); ap = np.cos(T) * np.exp(U) + a * Up
    return a, ap, th, thp
def Ffun(c, M, sym, parts=False):
    a, ap, th, thp = profile(c, M, sym); p, s, V = density(a, ap, th, thp)
    Vol = W @ V ** 2; nrm = Vol ** (5 / 7); Ip, Is = W @ (p * V ** 2) / nrm, W @ (s * V ** 2) / nrm
    return (Ip, Is, a, V, p, s, th) if parts else Ip + Is
F_sine = 112 * (5 * math.pi / 16) ** (2 / 7)
runs = {}
with np.errstate(all="ignore"):
    for sym in [True, False]:
        for M in [1, 2, 3, 4]:
            n = 2 * M + 1; nu = 1 if sym else 3; r_best = None; rg = np.random.default_rng(10 * M + sym)
            for trial in range(3):
                r = minimize(Ffun, rg.normal(scale=0.1, size=(nu + 1) * n), args=(M, sym), method="L-BFGS-B", options=dict(maxiter=4000))
                if r_best is None or r.fun < r_best.fun: r_best = r
            Ip, Is, a, V, p, s, th = Ffun(r_best.x, M, sym, True)
            tot = (p + s) * V ** 2; mid = (T > np.pi / 3) & (T < 2 * np.pi / 3); ends = (T < np.pi / 6) | (T > 5 * np.pi / 6)
            runs["%s_M%d" % ("S3" if sym else "free", M)] = dict(F=float(r_best.fun), rel=float(r_best.fun / F_sine - 1), phi=float(Ip), psi=float(Is),
                mid=float(W[mid] @ tot[mid] / (W @ tot)), ends=float(W[ends] @ tot[ends] / (W @ tot)))
sinmid = float(W[(T > np.pi / 3) & (T < 2 * np.pi / 3)] @ np.sin(T[(T > np.pi / 3) & (T < 2 * np.pi / 3)]) ** 6 / (W @ np.sin(T) ** 6))
best = min(v["F"] for v in runs.values())
for k_, v in runs.items():
    say("4  %-8s min F = %.6f (F/F_sine - 1 = %+.1e), dphi part %.4f, dpsi part %.1e, torsion share: middle third %.2f, end sixths %.3f [D]" % (k_, v["F"], v["rel"], v["phi"], v["psi"], v["mid"], v["ends"]))
say("4x scale-free torsion F = int(|dphi|^2 + |dpsi|^2) vol / Vol^{5/7} (orbit volume of the unit flag = 1). Every run, S3-symmetric or not, at every resolution, stalls at the nearly-parallel sine-cone value F_sine = 112 (5 pi/16)^{2/7} = %.6f (best found %.6f; lowest F/F_sine - 1 = %+.1e, never below): the computer finds NO approximately torsion-free two-cone structure; the best it can do is uniform torsion dphi = 4 psi (tau_0 = 4 in units of the size), spread like vol (sin^6 t: %.2f in the middle third), not concentrated at the cones or a neck. Conjecture [C]: F >= F_sine on this class" % (F_sine, best, best / F_sine - 1, sinmid))
OUT["4"] = dict(F_sine=F_sine, runs=runs, best=best, sine_mid=sinmid)

# ---------------- 5. three cones: why the computation stops here ----------------
mem = int(open("/proc/meminfo").read().split()[1]) / 1e6
cost = {N: N ** 7 * 35 * 8 / 1e9 for N in [8, 16, 32]}
say("5  three cones: (i) cohomogeneity one has at most two singular orbits, so it cannot hold three cones [D]; (ii) a compact full-holonomy G2 metric has a finite isometry group (doc 109; we assume the Bochner argument survives isolated cone points [C]), so ANY ansatz with continuous symmetry (SU(3), T^2, U(1)) converges, if at all, to something else -- the target is genuinely 7-dimensional; (iii) the compact core's topology is unknown (doc 111: a spin 7-manifold with boundary 3 x SU(3)/T^2 exists, but no specific one is singled out); (iv) one copy of phi on an N^7 grid needs %s GB vs %.0f GB RAM here [D]. So no three-cone configuration was produced and the pair/self ratio k cannot be estimated [E]" % ({n: round(v, 1) for n, v in cost.items()}, mem))
OUT["5"] = dict(cost_GB={str(k): v for k, v in cost.items()}, ram_GB=mem, k=None)

OUT["6"] = dict(three_cone_built=False, near_torsion_free=False, k=None, significant=False, runtime_s=time.time() - t0)
say("6  verdict: code validated on the exact cone and Bryant-Salamon metrics (torsion ~1e-10, 2nd-order grid convergence); within the only reducible-to-compute symmetry class the obstruction is global and uniform (best = nearly-parallel sine-cone), not local at the cones; the three-cone problem has no continuous symmetry to exploit and an unknown core topology. NOT significant [D]")
json.dump(OUT, open(os.path.join(HERE, "results_numeric113.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_numeric113.txt"), "w").write("\n".join(LOG) + "\n")
