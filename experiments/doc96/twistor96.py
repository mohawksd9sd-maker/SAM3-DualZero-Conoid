"""Doc 96: light-first via twistor theory, and the 'three zeros' mapped onto twistor geometry.  Numerical checks of the
structures used in the doc (originator of the framework and questions: Shawn Dykes).
Conventions: x^{AA'} = (1/sqrt2)[[t+z, x+iy],[x-iy, t-z]], Z = (omega^A, pi_A'), incidence omega = i x pi,
twistor norm  Sigma(Z) = omega^A conj(pi)_A + pi_A' conj(omega)^A'  (= 2 x helicity for a free massless particle)."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(96)
LOG = []; OUT = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def X(v):   # v = (t, x, y, z), complex allowed
    t, x, y, z = v; return np.array([[t + z, x + 1j * y], [x - 1j * y, t - z]], complex) / math.sqrt(2)
def norm(Z):
    w, p = Z[:2], Z[2:]; return float(np.real(w @ np.conj(p) + p @ np.conj(w)))
def Zof(x, pi): return np.concatenate([1j * X(x) @ pi, pi])
def mink(v): t, x, y, z = v; return t * t - x * x - y * y - z * z
def rc(n): return rng.normal(size=n) + 1j * rng.normal(size=n)

# ---- T1: the three regions PT+, PN, PT- and which spacetime points live where
res = {}
for lab, imv in (("real x", np.zeros(4)), ("Im x future timelike", np.array([1.0, 0.3, -0.2, 0.1])),
                 ("Im x past timelike", np.array([-1.0, 0.2, 0.3, -0.1])), ("Im x spacelike", np.array([0.2, 1.0, 0.0, 0.0]))):
    xr = rng.normal(size=4); x = xr + 1j * imv
    ns = np.array([norm(Zof(x, rc(2))) for _ in range(4000)])
    res[lab] = dict(min=float(ns.min()), max=float(ns.max()), frac_pos=float((ns > 1e-12).mean()), frac_neg=float((ns < -1e-12).mean()))
    say("T1 %-22s: twistor norms on its CP^1 line in [%+.3e, %+.3e] ; fraction PT+ %.2f, PT- %.2f" % (lab, ns.min(), ns.max(), res[lab]["frac_pos"], res[lab]["frac_neg"]))
# exact identity Sigma = -2 Im(x)^{AA'} conj(pi)_A pi_A'  (D)
x = rng.normal(size=4) + 1j * rng.normal(size=4); pi = rc(2)
lhs = norm(Zof(x, pi)); rhs = float(np.real(-2 * np.conj(pi) @ (X(np.imag(x)) @ pi)))
say("T1 identity Sigma(Z(x,pi)) = -2 Im(x).(pi-bar pi): %.10f vs %.10f" % (lhs, rhs))
OUT["T1"] = dict(regions=res, identity=[lhs, rhs])

# ---- T1b: Im x spacelike: the line (a Riemann sphere) is cut by PN along a circle into a PT+ disc and a PT- disc
imv = np.array([0.0, 1.0, 0.0, 0.0]); x = rng.normal(size=4) + 1j * imv
th = np.linspace(0, math.pi, 721); ph = np.linspace(0, 2 * math.pi, 1441, endpoint=False)
def pi_of(t, p): return np.array([math.cos(t / 2), math.sin(t / 2) * np.exp(1j * p)])
S = np.array([[norm(Zof(x, pi_of(t, p))) for p in ph[::12]] for t in th[::6]])
zero_theta = []
for j, p in enumerate(ph[::12]):
    col = S[:, j]; k = np.where(np.sign(col[:-1]) != np.sign(col[1:]))[0]
    zero_theta.append(len(k))
ev = np.linalg.eigvalsh(-2 * X(imv))     # Sigma restricted to the line is the Hermitian form -2 X(Im x) on pi
say("T1b Im x spacelike: the norm on the line is the Hermitian form -2 X(Im x), eigenvalues %s (signature (1,1) since det = (Im x)^2/2 < 0) -> its zero set in CP^1 is one circle; sign changes per meridian %s (<= 2) -> PN cuts the Riemann sphere along a circle (the 'junction'), PT+ disc on one side, PT- disc on the other" % (np.round(ev, 4).tolist(), sorted(set(zero_theta))))
OUT["T1b"] = dict(crossings=sorted(set(zero_theta)), eig=ev.tolist())

# ---- T2: points = lines, null separation = intersecting lines
def line(x): return np.stack([Zof(x, np.array([1, 0], complex)), Zof(x, np.array([0, 1], complex))])
x = rng.normal(size=4); k = rng.normal(size=3); k = np.concatenate([[np.linalg.norm(k)], k])
y_null = x + 0.7 * k; y_time = x + np.array([1.0, 0.1, 0.2, 0.0])
d_null = abs(np.linalg.det(np.vstack([line(x), line(y_null)]))); d_time = abs(np.linalg.det(np.vstack([line(x), line(y_time)])))
say("T2 det[Z1..Z4] for two points: null separated %.2e (lines meet = a shared light ray) ; timelike %.3f (= (x-y)^2-proportional, here (x-y)^2=%.3f)" % (d_null, d_time, mink(y_time - x)))
OUT["T2"] = dict(det_null=d_null, det_time=d_time, interval=mink(y_time - x))

# ---- T3: Penrose transform of f = 1/((A.Z)(B.Z)) (homogeneity -2 -> helicity 0) and the wave equation
A, B = rc(4), rc(4)
def phi(xv):
    # phi(x) = (1/2 pi i) oint f(i x pi, pi) <pi d pi>, pi = (1, z): residue at the zero of A.Z(z)
    M = np.vstack([np.concatenate([1j * X(xv) @ np.array([1, 0]), [1, 0]]), np.concatenate([1j * X(xv) @ np.array([0, 1]), [0, 1]])])  # Z(z) = M0 + z M1
    a0, a1 = A @ M[0], A @ M[1]; b0, b1 = B @ M[0], B @ M[1]
    z = -a0 / a1
    return 1 / (a1 * (b0 + z * b1))
def box(fn, x0, h=1e-3):
    tot = 0
    for i, s in enumerate((1, -1, -1, -1)):
        e = np.zeros(4); e[i] = h
        tot += s * (fn(x0 + e) - 2 * fn(x0) + fn(x0 - e)) / h ** 2
    return tot
x0 = rng.normal(size=4) * 0.3
bx = box(phi, x0); scale = abs(phi(x0)) / 0.3 ** 2
# a non-solution for contrast: phi^2
bx2 = box(lambda v: phi(v) ** 2, x0)
say("T3 Penrose transform: |box phi| = %.2e vs field scale %.2e (solves the massless wave equation) ; contrast |box phi^2| = %.2e" % (abs(bx), scale, abs(bx2)))
OUT["T3"] = dict(box=abs(bx), scale=scale, box_phi2=abs(bx2))
say("T3 homogeneity n <-> helicity h = -(n+2)/2: n = -4, -3, -2, -1, 0 -> h = %s" % [-(n + 2) / 2 for n in (-4, -3, -2, -1, 0)])

# ---- T4: helicity as little-group weight of Parke-Taylor (same weight as twistor homogeneity)
def ang(a, b): return a[0] * b[1] - a[1] * b[0]
def PT(lams, neg):
    n = len(lams); den = np.prod([ang(lams[i], lams[(i + 1) % n]) for i in range(n)])
    return ang(lams[neg[0]], lams[neg[1]]) ** 4 / den
lams = [rc(2) for _ in range(6)]; t = 1.7 + 0.4j
w = {}
for i, h in ((0, -1), (1, -1), (2, +1), (4, +1)):
    l2 = [l.copy() for l in lams]; l2[i] = t * l2[i]
    w[i] = complex(PT(l2, (0, 1)) / PT(lams, (0, 1)))
    say("T4 MHV 6-gluon, scale lambda_%d by t: A -> t^%d A expected (helicity %+d): ratio/t^(-2h) = %.12f" % (i + 1, -2 * h, h, abs(w[i] / t ** (-2 * h))))
OUT["T4"] = {str(k): [v.real, v.imag] for k, v in w.items()}

# ---- T5: mass from the infinity twistor; Lambda from its degeneracy
p1, p2 = rc(2), rc(2)
P = np.outer(np.conj(p1), p1) + np.outer(np.conj(p2), p2)      # p^{AA'} = sum_i pibar_i^A pi_i^A'  (real, future timelike)
m2 = float(np.real(np.linalg.det(P))); I12 = ang(p1, p2)
say("T5 two-twistor massive state: det p = m^2 = %.10f ; |I(Z1,Z2)|^2 = |<pi1 pi2>|^2 = %.10f" % (m2, abs(I12) ** 2))
eps = np.array([[0, 1], [-1, 0]], complex)
def Iinf(lam):   # infinity twistor I_{alpha beta} with cosmological constant (units where the conformal factor is 1)
    return np.block([[lam / 6 * eps, np.zeros((2, 2))], [np.zeros((2, 2)), eps]])
dets = {l: float(np.real(np.linalg.det(Iinf(l)))) for l in (0.0, 1.0, -1.0, 3.0)}
ranks = {l: int(np.linalg.matrix_rank(Iinf(l))) for l in (0.0, 1.0, -1.0)}
say("T5 infinity twistor: det I(Lambda) = (Lambda/6)^2 -> %s ; rank %s : non-degenerate iff Lambda != 0, sign of Lambda NOT fixed (det even in Lambda)" % (dets, ranks))
OUT["T5"] = dict(m2=m2, I12sq=abs(I12) ** 2, dets={str(k): v for k, v in dets.items()}, ranks={str(k): v for k, v in ranks.items()})
# massless limit: photon = one twistor; massive -> massless when <pi1 pi2> -> 0
p2b = p1 * (1 + 1e-6) + 1e-7 * rc(2)
Pb = np.outer(np.conj(p1), p1) + np.outer(np.conj(p2b), p2b)
say("T5 aligning pi2 -> pi1 drives m^2 = |<pi1 pi2>|^2 -> %.2e (the m^2 = 0 boundary: two twistors collapse to one null direction)" % float(np.real(np.linalg.det(Pb))))

# ---- T6: three-point finite space (+0, central, -0): Connes distance (paths must pass through the centre)
m1, m2c = 2.0, 0.5
# D_F links + <-> c (m1) and c <-> - (m2), no direct + <-> - link.  For a = diag(a+, ac, a-), ||[D,a]|| = max(m1|a+-ac|, m2|ac-a-|)
best = 0.0
for _ in range(200000):
    a = rng.normal(size=3) * 5
    nrm = max(m1 * abs(a[0] - a[1]), m2c * abs(a[1] - a[2]))
    best = max(best, abs(a[0] - a[2]) / nrm)
say("T6 three-point spectral triple, d(+0,-0) = %.4f (sampled sup) vs 1/m1 + 1/m2 = %.4f : the distance adds through the junction" % (best, 1 / m1 + 1 / m2c))
OUT["T6"] = dict(d_sampled=best, d_exact=1 / m1 + 1 / m2c)
json.dump(OUT, open(os.path.join(HERE, "results_twistor96.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_twistor96.txt"), "w").write("\n".join(LOG) + "\n")
