"""Doc 91: Shawn Dykes' figure-eight / 'absolute zero' layer -- the most rigorous existing structures that express it,
and whether they predict anything checkable.  Nothing in docs 1-90 is changed.  Framework / vision: Shawn Dykes.
A. Lemniscate = Euclidean inversion of the relativistic mass shell; node = light cone (never reached); c-invariance.
B. Dual-Zero eps(n) = w0 (-1)^n n^-n embedded as signed proper-time rates of a boost ladder (definition, not derivation).
C. Algebraic geometry of the lemniscate: singular points in CP^2, arithmetic vs geometric genus; Cassini deformation.
D. Figure-eight knot 4_1: Seifert/Burau Alexander polynomial, determinant, signature, hyperbolic volume, braid word.
E. Universal cover of the figure-eight graph = 4-regular tree = Bruhat-Tits tree of PGL2(Q_3); sphere growth.
F. Numerology control: constants of the structure vs measured dimensionless ratios, with a look-elsewhere control.
G. Koide relation as a null-vector condition (45 deg = node tangent angle): leptons vs quarks."""
import json, math, os, random, itertools
import numpy as np
import sympy as sp
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
out = {}

# ---------------- A. inversion of the mass shell
x, y, X, Y, m, R, eta = sp.symbols("x y X Y m R eta", real=True)
a = R ** 2 / m
hyper = x ** 2 - y ** 2 - m ** 2
inv = {x: R ** 2 * X / (X ** 2 + Y ** 2), y: R ** 2 * Y / (X ** 2 + Y ** 2)}      # inversion is an involution
img = sp.factor(sp.together(hyper.subs(inv)))
lemn = (X ** 2 + Y ** 2) ** 2 - a ** 2 * (X ** 2 - Y ** 2)
num = sp.numer(sp.together(img))
ratio = sp.simplify(num / sp.expand(lemn * m ** 2))
out["A_inversion_identity_ratio"] = str(ratio)                # constant => same curve
P = sp.Matrix([m * sp.cosh(eta), m * sp.sinh(eta)])
Q = R ** 2 * P / (P.dot(P))
rQ = sp.simplify(sp.sqrt(Q.dot(Q)))
v = sp.tanh(eta); gam = sp.cosh(eta)
costh = sp.simplify(Q[0] / rQ)
chk_r = sp.simplify(rQ - a * costh / gam)
chk_tan = sp.simplify(Q[1] / Q[0] - v)
chk_on = sp.simplify(((Q[0] ** 2 + Q[1] ** 2) ** 2 - a ** 2 * (Q[0] ** 2 - Q[1] ** 2)))
out["A_checks"] = dict(r_equals_a_costheta_over_gamma=str(chk_r), polar_tan_equals_v=str(chk_tan), on_lemniscate=str(chk_on))
# node approach: eta -> +-inf gives (0,0) with slope -> +-1 (null lines), never reached at finite eta
lim_r = sp.limit(rQ.subs({m: 1, R: 1}), eta, sp.oo)
lim_slope = sp.limit((Q[1] / Q[0]).subs({m: 1, R: 1}), eta, sp.oo)
out["A_node"] = dict(r_limit=str(lim_r), slope_limit=str(lim_slope), r_at_finite_eta_positive=bool(sp.simplify(rQ.subs({m: 1, R: 1, eta: 50})) > 0))
# Lorentz boosts conjugated by inversion preserve the lemniscate and the node tangents (c exactly invariant)
def boost(p, xi):
    return np.array([p[0] * math.cosh(xi) + p[1] * math.sinh(xi), p[0] * math.sinh(xi) + p[1] * math.cosh(xi)])
def invert(p, Rv=1.0):
    return Rv * Rv * p / (p @ p)
rng = np.random.default_rng(91)
res, tang = [], []
for _ in range(2000):
    e0, xi = rng.normal(0, 2), rng.normal(0, 2)
    q = invert(np.array([math.cosh(e0), math.sinh(e0)]))        # a = 1 (m = R = 1)
    q2 = invert(boost(invert(q), xi))
    res.append(abs((q2 @ q2) ** 2 - (q2[0] ** 2 - q2[1] ** 2)))
for s in (+1, -1):
    t = np.array([1.0, s]) * 1e-6
    t2 = invert(boost(invert(t), 0.7))
    tang.append(float(t2[1] / t2[0]))
out["A_boost_invariance"] = dict(max_residual=float(max(res)), null_tangent_slopes_after_boost=tang)
MP_ = 2.435e18
out["A_sizes_a_over_MP"] = {k: MP_ / mm for k, mm in {"electron": 0.51099895e-3, "top": 172.6, "Planck": MP_}.items()}

# ---------------- B. Dual-Zero as a boost ladder
w0 = 0.927
lad = []
for n in range(1, 9):
    e = w0 * (-1) ** n * n ** (-n)
    et = (-1) ** n * math.acosh(1 / abs(e))                    # sech|eta_n| = |eps(n)|, sign = direction (+c / -c)
    lad.append(dict(n=n, eps=e, eta=et, v=math.tanh(et), signed_dtau_dt=math.copysign(1 / math.cosh(et), et)))
out["B_ladder"] = lad
out["B_identity_max_dev"] = max(abs(q["signed_dtau_dt"] - q["eps"]) for q in lad)

# ---------------- C. algebraic geometry
Xp, Yp, Zp, A_, B_ = sp.symbols("X Y Z A B")
def singular_points(F):
    eqs = [sp.diff(F, s) for s in (Xp, Yp, Zp)]
    pts = set()
    for chart, sub in (("Z=1", {Zp: 1}), ("Z=0,X=1", {Zp: 0, Xp: 1})):
        sol = sp.solve([e.subs(sub) for e in eqs] + [F.subs(sub)], dict=True)
        for s_ in sol:
            pts.add((chart, tuple(sorted((str(k), str(vv)) for k, vv in s_.items()))))
    return sorted(pts)
F_lem = (Xp ** 2 + Yp ** 2) ** 2 - A_ ** 2 * (Xp ** 2 - Yp ** 2) * Zp ** 2
F_cas = (Xp ** 2 + Yp ** 2) ** 2 - 2 * A_ ** 2 * (Xp ** 2 - Yp ** 2) * Zp ** 2 - (B_ ** 4 - A_ ** 4) * Zp ** 4
sl = singular_points(F_lem.subs(A_, 1))
sc = singular_points(F_cas.subs({A_: 1, B_: sp.Rational(6, 5)}))
# node test (nondegenerate Hessian of the local equation) at each singular point of the lemniscate
def local_hessian_det(F, chart, pt):
    d = dict(pt)
    if chart == "Z=1":
        f = F.subs(Zp, 1); vs = (Xp, Yp); p0 = {Xp: sp.sympify(d.get("X", 0)), Yp: sp.sympify(d.get("Y", 0))}
    else:
        f = F.subs(Xp, 1); vs = (Yp, Zp); p0 = {Yp: sp.sympify(d.get("Y", 0)), Zp: sp.sympify(d.get("Z", 0))}
    H = sp.hessian(f, vs).subs(p0)
    return sp.simplify(H.det())
out["C_lemniscate_singular_points"] = [dict(chart=c, point=p, hessian_det=str(local_hessian_det(F_lem.subs(A_, 1), c, p))) for c, p in sl]
out["C_cassini_singular_points_b_ne_a"] = [dict(chart=c, point=p) for c, p in sc]
out["C_genus"] = dict(arithmetic=3, lemniscate_geometric=3 - len(sl), cassini_geometric=3 - len(sc))
t_ = sp.symbols("t")
xr = sp.cos(t_) / (1 + sp.sin(t_) ** 2); yr = sp.sin(t_) * sp.cos(t_) / (1 + sp.sin(t_) ** 2)
out["C_rational_parametrisation_check"] = str(sp.simplify((xr ** 2 + yr ** 2) ** 2 - (xr ** 2 - yr ** 2)))

# ---------------- D. figure-eight knot 4_1
tt = sp.symbols("t")
V = sp.Matrix([[-1, 1], [0, 1]])                                  # a Seifert matrix of 4_1
alex = sp.expand(sp.det(V - tt * V.T))
sig = int(sum(np.sign(np.linalg.eigvalsh(np.array((V + V.T).tolist(), dtype=float)))))
detk = abs(alex.subs(tt, -1))
# reduced Burau representation of B_3, closure of beta = s1 s2^-1 s1 s2^-1
s1 = sp.Matrix([[-tt, 1], [0, 1]]); s2 = sp.Matrix([[1, 0], [tt, -tt]])
beta = s1 * s2.inv() * s1 * s2.inv()
alex_burau = sp.factor(sp.simplify((sp.eye(2) - beta).det() * (1 - tt) / (1 - tt ** 3)))
vol = 3 * mp.clsin(2, 2 * mp.pi / 3)                              # 6 * Lobachevsky(pi/3) = 3 Cl_2(2pi/3)
mono = np.array([[2, 1], [1, 1]]); ev = sorted(np.linalg.eigvals(mono).real)
out["D_figure_eight"] = dict(alexander_seifert=str(alex), alexander_burau=str(alex_burau), determinant=int(detk), signature=sig,
                             hyperbolic_volume=float(vol), braid_word="s1 s2^-1 s1 s2^-1", braid_exponent_sum=0,
                             monodromy_eigenvalues=[float(e) for e in ev], phi_squared=float(((1 + 5 ** 0.5) / 2) ** 2),
                             tricolourable=bool(detk % 3 == 0))

# ---------------- E. universal cover of the figure-eight graph
gens = ["a", "A", "b", "B"]; inv_ = {"a": "A", "A": "a", "b": "B", "B": "b"}
layer, seen, sizes = [""], {""}, []
for n in range(1, 8):
    nxt = []
    for w in layer:
        for g in gens:
            if w and inv_[g] == w[-1]:
                continue
            nxt.append(w + g)
    sizes.append(len(nxt)); layer = nxt
out["E_tree"] = dict(sphere_sizes=sizes, formula=[4 * 3 ** (n - 1) for n in range(1, 8)], degree=4, p_bruhat_tits=3,
                     rose_k_petals_p=[(k, 2 * k - 1, sp.isprime(2 * k - 1)) for k in range(1, 8)])

# ---------------- F. numerology with look-elsewhere control
lem = float(mp.gamma(0.25) ** 2 / (2 * mp.sqrt(2 * mp.pi)))          # lemniscate constant varpi = 2 int_0^1 du/sqrt(1-u^4)
assert abs(lem - float(2 * mp.quad(lambda u: 1 / mp.sqrt(1 - u ** 4), [0, 0.5, 1]))) < 1e-8
gauss = float(lem / mp.pi)
CONST = {"varpi": lem, "Gauss_G": gauss, "vol_4_1": float(vol), "phi2": float(((1 + 5 ** 0.5) / 2) ** 2), "three": 3.0, "five": 5.0}
TARG = {"m_mu/m_e": 206.7682830, "m_tau/m_mu": 1776.93 / 105.6583755, "m_p/m_e": 1836.15267343, "M_W/M_Z": 80.3625 / 91.1876,
        "M_h/M_Z": 125.13 / 91.1876, "m_t/M_W": 172.60 / 80.3625, "M_h/v": 125.13 / 246.22, "sin2thW_MSbar": 0.23122,
        "alpha_inv": 137.035999, "alpha_s": 0.1180, "sin_thetaC": 0.2250, "m_t/M_h": 172.60 / 125.13}
def candidates(cs):
    vals = []
    for c in cs:
        for k in (-2, -1, 1, 2, 3):
            for p_ in range(1, 7):
                for q_ in range(1, 7):
                    if math.gcd(p_, q_) == 1:
                        vals.append(p_ / q_ * c ** k)
    return np.array(vals)
def hits(cs, tol=1e-3):
    vals = candidates(cs)
    return sum(bool(np.any(np.abs(vals / t - 1) < tol)) for t in TARG.values())
obs = hits(list(CONST.values()))
random.seed(91)
ctrl = [hits([math.exp(random.uniform(math.log(0.5), math.log(6))) for _ in range(len(CONST))]) for _ in range(400)]
out["F_numerology"] = dict(constants=CONST, n_targets=len(TARG), observed_hits=obs, control_mean=float(np.mean(ctrl)),
                           p_value=float(np.mean([c >= obs for c in ctrl])), matches=[k for k, t in TARG.items()
                           if np.any(np.abs(candidates(list(CONST.values())) / t - 1) < 1e-3)])

# ---------------- G. Koide as a null vector (45 deg)
def koide(ms):
    s = sum(ms); r = sum(math.sqrt(q) for q in ms)
    return s / r ** 2
me, mmu, mtau, dtau = 0.51099895000, 105.6583755, 1776.93, 0.09        # PDG [I]
Ql = koide([me, mmu, mtau])
dQ = (koide([me, mmu, mtau + dtau]) - koide([me, mmu, mtau - dtau])) / 2
mz_up = [1.23e-3, 0.620, 168.26]; mz_dn = [2.67e-3, 53.16e-3, 2.839]   # running masses at M_Z (Xing-Zhang-Zhou 2020) [R]
w = np.sqrt([me, mmu, mtau]); n3 = np.ones(3) / math.sqrt(3)
out["G_koide"] = dict(Q_leptons=Ql, sigma=abs(dQ), pull=(Ql - 2 / 3) / abs(dQ), Q_up_MZ=koide(mz_up), Q_down_MZ=koide(mz_dn),
                      angle_deg_leptons=math.degrees(math.acos((w @ n3) / np.linalg.norm(w))),
                      minkowski_norm_over_norm2=((w @ n3) ** 2 - (w @ w - (w @ n3) ** 2)) / (w @ w))
json.dump(out, open(os.path.join(HERE, "results_fig91.json"), "w"), indent=1, default=str)
for k, val in out.items():
    print(k, ":", val if not isinstance(val, list) or len(str(val)) < 600 else str(val)[:600])
