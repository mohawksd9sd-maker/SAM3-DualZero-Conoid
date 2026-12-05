"""Doc 147 - Dorey's constant C free (S-duality on T0 dropped): tuned double zero and non-SUSY minima.
Originator: Shawn Dykes. Criteria: experiments/doc147/criteria147.json (pre-registered, commit 820fb89). Free, local, light."""
import json, os, sys, time, math
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares, brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc134"))
import constant134 as c134   # doc 134 model, reused unchanged

mp.mp.dps = 30
KEYS = c134.KEYS
PROG = os.environ.get("SDUAL_PROGRESS", "/workspace/sam3-sdual-progress.txt")
RE_MIN, RE_MAX, IM_MIN, IM_MAX = -1.0, 1.0, 0.25, 6.0
RE_EDGES = np.linspace(-1, 1, 9)
IM_EDGES = np.array([0.25, 0.4, 0.55, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0])


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} doc147 {msg}"
    print(line, flush=True)
    try:
        open(PROG, "a").write(line + "\n")
    except Exception:
        pass


# ---------- way 2 building block: explicit q-series (independent of mpmath jtheta) ----------
NQ = 400


def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


_SIG = np.array([0] + [sigma(n) for n in range(1, NQ + 1)], dtype=float)
R4 = np.zeros(NQ + 1); R4[0] = 1
for n in range(1, NQ + 1):
    R4[n] = 8 * _SIG[n] - (32 * _SIG[n // 4] if n % 4 == 0 else 0)
T2C = np.zeros(NQ + 1)
for n in range(1, NQ + 1, 2):
    T2C[n] = 16 * _SIG[n]
NN = np.arange(NQ + 1)
SGN = (-1.0) ** NN


def thetas4_q(tau):
    """theta2^4, theta3^4, theta4^4 and their tau-derivatives from divisor-sum q-series, q = e^{i pi tau} (numpy)."""
    tau = np.asarray(tau, dtype=complex)
    q = np.exp(1j * np.pi * tau)
    P = q[..., None] ** NN                      # q^n
    D = 1j * np.pi * NN                          # d/dtau q^n = i pi n q^n
    t3 = P @ R4; t4 = P @ (R4 * SGN); t2 = P @ T2C
    d3 = P @ (R4 * D); d4 = P @ (R4 * SGN * D); d2 = P @ (T2C * D)
    return (t2, t3, t4), (d2, d3, d4)


def ek_q(tau, deriv=False):
    (t2, t3, t4), (d2, d3, d4) = thetas4_q(tau)
    c = -0.25
    if not deriv:
        return {"w1": c * (t3 + t4) / 3, "w1+w2": c * (t2 - t4) / 3, "w2": -c * (t2 + t3) / 3}
    return {"w1": c * (d3 + d4) / 3, "w1+w2": c * (d2 - d4) / 3, "w2": -c * (d2 + d3) / 3}


def E2_q(tau):
    tau = np.asarray(tau, dtype=complex)
    q = np.exp(2j * np.pi * tau)
    n = NN[1:]
    return 1 - 24 * (q[..., None] ** n) @ _SIG[1:]


def eta_q(tau):
    tau = np.asarray(tau, dtype=complex)
    q = np.exp(2j * np.pi * tau)
    return np.exp(2j * np.pi * tau / 24) * np.prod(1 - q[..., None] ** NN[1:], axis=-1)


# ---------- argument principle (way 2 counting) ----------
def winding(fp, x0, x1, y0, y1, n0=400):
    """number of zeros of fp inside the rectangle, with adaptive refinement so every arg step < 0.3 rad"""
    edges = [(complex(x0, y0), complex(x1, y0)), (complex(x1, y0), complex(x1, y1)),
             (complex(x1, y1), complex(x0, y1)), (complex(x0, y1), complex(x0, y0))]
    total = 0.0; minabs = np.inf
    for a, b in edges:
        n = n0
        while True:
            z = a + (b - a) * np.linspace(0, 1, n + 1)
            v = fp(z)
            minabs = min(minabs, float(np.min(np.abs(v))))
            dphi = np.angle(v[1:] / v[:-1])
            if np.max(np.abs(dphi)) < 0.3 or n > 200000:
                break
            n *= 4
        total += dphi.sum()
    return total / (2 * np.pi), minabs


def cell_counts(fp):
    out = []
    for i in range(len(RE_EDGES) - 1):
        for j in range(len(IM_EDGES) - 1):
            w, m = winding(fp, RE_EDGES[i], RE_EDGES[i + 1], IM_EDGES[j], IM_EDGES[j + 1])
            out.append(dict(cell=[float(RE_EDGES[i]), float(RE_EDGES[i + 1]), float(IM_EDGES[j]), float(IM_EDGES[j + 1])],
                            winding=float(w), count=int(round(w)), min_abs_on_edge=m))
    return out


def in_cell(t, cell):
    return cell[0] <= t.real < cell[1] and cell[2] <= t.imag < cell[3]


# ---------- way 1: findroot on mp.diff of the doc 134 theta-constant e_k ----------
def roots_of(fun, starts, dedup=1e-10):
    roots = []
    for s in starts:
        try:
            r = mp.findroot(fun, mp.mpc(*s), tol=1e-40, maxsteps=60)
        except Exception:
            continue
        rc = complex(r)
        if not (RE_MIN <= rc.real < RE_MAX and IM_MIN <= rc.imag < IM_MAX):
            continue
        if abs(fun(r)) > 1e-22:
            continue
        if any(abs(rc - complex(q)) < dedup for q in roots):
            continue
        roots.append(r)
    return roots


STARTS = [(x, y) for x in np.linspace(-1, 1, 17) for y in (0.28, 0.33, 0.4, 0.48, 0.58, 0.7, 0.85, 1.05, 1.3, 1.7, 2.3, 3.2, 4.5, 5.6)]


def edge_hit(t):
    return min(abs(t.real - e) for e in RE_EDGES) < 1e-6 or min(abs(t.imag - e) for e in IM_EDGES) < 1e-6


# ---------- K1 controls (doc 134 at C = 0) ----------
def K1():
    d_i_theta = abs(mp.diff(lambda t: c134.ek(t)["w1+w2"], mp.mpc(0, 1)))
    d_i_q = abs(ek_q(1j, deriv=True)["w1+w2"])
    T = [mp.mpc(0, 1), mp.mpc(0.2, 2), mp.mpc(-0.1, 1.5), mp.mpc(0.3, 3)]
    x = np.array([float(mp.re(t)) for t in T] + [float(mp.im(t)) for t in T])
    F1 = float(np.max(np.abs(c134.Fterms(c134.make_W("w1+w2", "1", 1.0), x)[0])))
    F2 = float(np.max(np.abs(c134.Fterms(c134.make_W("w1+w2", "eta^-12", 1.0), x)[0])))
    r2 = c134.C2()
    # cross-check of the two e_k implementations at random points
    pts = [complex(a, b) for a, b in zip(np.linspace(-0.9, 0.9, 7), np.linspace(0.3, 3, 7))]
    xdiff = max(abs(complex(c134.ek(mp.mpc(p))[k]) - ek_q(p)[k]) for p in pts for k in KEYS)
    ddiff = max(abs(complex(mp.diff(lambda t: c134.ek(t)[k], mp.mpc(p))) - ek_q(p, deriv=True)[k]) for p in pts for k in KEYS)
    ok = abs(d_i_theta - 0.25407855598444484) < 1e-12 and abs(d_i_q - 0.25407855598444484) < 1e-10 and abs(F1 - 0.027644075813363016) < 1e-9 \
        and abs(F2 - 0.6542413314353429) < 1e-8 and r2["pass_"] and xdiff < 1e-10 and ddiff < 1e-9
    return dict(de_dtau_at_i_theta=float(d_i_theta), de_dtau_at_i_qseries=float(d_i_q), F_T0_h1=F1, F_T0_heta=F2,
                doc134_C2_pass=r2["pass_"], doc134_C2_nroots=r2["n_roots"], theta_vs_qseries_e=float(xdiff), theta_vs_qseries_de=float(ddiff), pass_=bool(ok))


# ---------- A1: constant C ----------
def A1():
    res = {}
    allok = True
    for k in KEYS:
        fp = lambda t, k=k: mp.diff(lambda z: c134.ek(z)[k], t)
        rts = roots_of(fp, STARTS)
        cells = cell_counts(lambda z, k=k: ek_q(z, deriv=True)[k])
        n_wind = sum(c["count"] for c in cells)
        mism = []
        for c in cells:
            nr = sum(1 for r in rts if in_cell(complex(r), c["cell"]))
            if nr != c["count"] or abs(c["winding"] - c["count"]) > 1e-3:
                mism.append(dict(cell=c["cell"], winding=c["winding"], n_way1=nr))
        rows = []
        for r in rts:
            e = c134.ek(r)[k]; C = -e
            f2 = mp.diff(lambda z: c134.ek(z)[k], r, 2)
            f1 = fp(r)
            Fmax = []
            for hname in ("1", "eta^-12"):
                for A in (1.0, 7.0):
                    def W(T, hname=hname, A=A, C=C):
                        T0, T1, T2, T3 = T
                        h = 1 if hname == "1" else c134.eta(T0) ** (-12)
                        return A * h * (c134.ek(T0)[k] + C) / (T1 * T2 * T3)
                    Ts = [r, mp.mpc(0.2, 2.5), mp.mpc(-0.4, 1.7), mp.mpc(0.1, 4.0)]
                    x = np.array([float(mp.re(t)) for t in Ts] + [float(mp.im(t)) for t in Ts])
                    Fmax.append(float(np.max(np.abs(c134.Fterms(W, x)[0]))))
            rc = complex(r)
            rows.append(dict(tau=[rc.real, rc.imag], C_star=[float(mp.re(C)), float(mp.im(C))], abs_C=float(abs(C)),
                             abs_fprime=float(abs(f1)), abs_f2=float(abs(f2)), Fmax_h_A=Fmax, edge_hit=edge_hit(rc),
                             valid_Im_ge_1=rc.imag >= 1, valid_Im_ge_3=rc.imag >= 3, j=float(abs(c134.jinv(r)))))
        ok_rows = all(rw["abs_fprime"] < 1e-20 and rw["abs_f2"] > 1e-6 and max(rw["Fmax_h_A"]) < 1e-15 and rw["abs_C"] > 1e-6 for rw in rows)
        agree = len(mism) == 0 and not any(rw["edge_hit"] for rw in rows)
        allok &= ok_rows and agree
        res[k] = dict(n_roots_way1=len(rts), n_roots_way2=n_wind, mismatched_cells=mism, roots=rows, rows_ok=bool(ok_rows), ways_agree=bool(agree))
        log(f"A1 {k}: way1 {len(rts)} roots, way2 winding {n_wind}, mismatches {len(mism)}, valid(Im>=1) {sum(r['valid_Im_ge_1'] for r in rows)}")
    nvalid = sum(rw["valid_Im_ge_1"] for k in KEYS for rw in res[k]["roots"])
    ntot = sum(len(res[k]["roots"]) for k in KEYS)
    if not allok:
        verdict = "UNDETERMINED"
    elif nvalid > 0:
        verdict = "DOUBLE_ZERO_CONSTANT_C_IN_VALIDITY"
    elif ntot > 0:
        verdict = "DOUBLE_ZERO_CONSTANT_C_ONLY_OUTSIDE_VALIDITY"
    else:
        verdict = "NOT_FOUND_CONSTANT_C"
    return dict(per_k=res, n_total=ntot, n_valid_Im_ge_1=nvalid, verdict=verdict, pass_=bool(allok))


# ---------- K2: positive control for the double-zero finder ----------
def K2():
    tau0 = mp.mpc(0.3, 1.4)
    f = lambda t: (t - tau0) ** 2 * (1 + c134.ek(t)["w1"])            # = e_w1 + C with C = -e_w1 + (t-tau0)^2 (1+e_w1)
    fp = lambda t: mp.diff(f, t)
    t0c = complex(tau0)
    fpq = lambda z: (z - t0c) * (2 * (1 + ek_q(z)["w1"]) + (z - t0c) * ek_q(z, deriv=True)["w1"])
    rts = roots_of(fp, STARTS)
    cells = cell_counts(fpq)
    mism = sum(1 for c in cells if sum(1 for r in rts if in_cell(complex(r), c["cell"])) != c["count"])
    found = [r for r in rts if abs(complex(r) - t0c) < 1e-12]
    ok = len(found) == 1 and abs(f(found[0])) < 1e-20 and mism == 0
    return dict(n_roots=len(rts), detected_tau0=bool(found), mismatched_cells=mism, pass_=bool(ok))


# ---------- A2: two-parameter C ----------
def A2():
    rows = []
    taus = [mp.mpc(a, b) for a in (-0.5, 0.0, 0.3, 0.5) for b in (1.0, 1.5, 2.0, 3.0)]
    fams = {"c0+c1*q": lambda t: mp.exp(2j * mp.pi * t), "c0+c1*E2": lambda t: c134.Eis(2, t)}
    ok = True
    for fam, g in fams.items():
        for k in KEYS:
            for t in taus:
                e = c134.ek(t)[k]; de = mp.diff(lambda z: c134.ek(z)[k], t)
                gv = g(t); dg = mp.diff(g, t)
                if abs(dg) < 1e-25:
                    rows.append(dict(fam=fam, k=k, tau=[float(mp.re(t)), float(mp.im(t))], solvable=False)); continue
                c1 = -de / dg; c0 = -e - c1 * gv
                f = lambda z: c134.ek(z)[k] + c0 + c1 * g(z)
                r0, r1, r2 = abs(f(t)), abs(mp.diff(f, t)), abs(mp.diff(f, t, 2))
                good = r0 < 1e-20 and r1 < 1e-15 and r2 > 1e-24   # f'' != 0: 1e6 x the dps-30 noise floor (fix of a first-run absolute 1e-8, see write-up)
                ok &= good
                rows.append(dict(fam=fam, k=k, tau=[float(mp.re(t)), float(mp.im(t))], solvable=True, abs_c0=float(abs(c0)), abs_c1=float(abs(c1)),
                                 f=float(r0), fprime=float(r1), f2=float(r2), f2_over_e2=float(r2 / abs(mp.diff(lambda z: c134.ek(z)[k], t, 2))), ok=bool(good)))
    rng_ = {}
    for fam in fams:
        sel = [r for r in rows if r["fam"] == fam and r.get("solvable")]
        rng_[fam] = dict(abs_c0=[min(r["abs_c0"] for r in sel), max(r["abs_c0"] for r in sel)], abs_c1=[min(r["abs_c1"] for r in sel), max(r["abs_c1"] for r in sel)])
    allsolv = all(r.get("solvable") for r in rows)
    return dict(rows=rows, ranges=rng_, tag="TWO_PARAMETER_TUNING_ALWAYS_POSSIBLE" if (ok and allsolv) else "NOT_ALWAYS", pass_=bool(ok))


# ---------- B: SUGRA potential (numpy, analytic derivatives) ----------
WTS = np.array([4.0, 1.0, 1.0, 1.0])


def model(k, hname, C, W0=0.0):
    """returns function T(4 complex) -> (W, dW array)"""
    def f(T):
        T = np.asarray(T, dtype=complex)
        T0 = T[0]
        e = ek_q(T0)[k] + C; de = ek_q(T0, deriv=True)[k]
        if hname == "1":
            h, dh = 1.0, 0.0
        else:
            h = eta_q(T0) ** (-12); dh = -np.pi * 1j * E2_q(T0) * h
        P = T[1] * T[2] * T[3]
        Wm = h * e / P
        W = Wm + W0
        dW = np.array([(dh * e + h * de) / P, -Wm / T[1], -Wm / T[2], -Wm / T[3]])
        return W, dW
    return f


def V_of(fun, x, wts=WTS):
    n = len(wts)
    T = x[:n] + 1j * x[n:]
    y = x[n:]
    W, dW = fun(T)
    eK = 1.0 / np.prod(y ** wts)
    DW = dW - wts * W / (T - np.conj(T))
    Kinv = 4 * y ** 2 / wts
    return float(eK * (np.sum(Kinv * np.abs(DW) ** 2) - 3 * abs(W) ** 2))


def V_bound(fun, x):
    """way 1 analytic form: e^K [K^00 |D0W|^2 + sum |W|^2 |x+3iy|^2/|T|^2 - 3|W|^2]"""
    T = x[:4] + 1j * x[4:]; y = x[4:]
    W, dW = fun(T)
    eK = 1.0 / np.prod(y ** WTS)
    D0 = dW[0] - 4 * W / (T[0] - np.conj(T[0]))
    s = sum(abs(W) ** 2 * abs(T[i].real + 3j * T[i].imag) ** 2 / abs(T[i]) ** 2 for i in (1, 2, 3))
    return float(eK * (4 * y[0] ** 2 / 4 * abs(D0) ** 2 + s - 3 * abs(W) ** 2)), float(eK * (s - 3 * abs(W) ** 2))


def grad(fun, x, wts=WTS, h=1e-5):
    g = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = h * max(1.0, abs(x[i]))
        g[i] = (V_of(fun, x + e, wts) - V_of(fun, x - e, wts)) / (2 * e[i])
    return g


def hessian(fun, x, wts=WTS, h=1e-4):
    n = len(x); H = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = h * max(1.0, abs(x[i]))
        H[:, i] = (grad(fun, x + e, wts) - grad(fun, x - e, wts)) / (2 * e[i])
    return 0.5 * (H + H.T)


def find_crit(fun, x0, lo, hi, wts=WTS):
    def r(x):
        v = V_of(fun, x, wts)
        return grad(fun, x, wts) / max(abs(v), 1e-300)
    try:
        s = least_squares(r, x0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
    except Exception as ex:
        return dict(ok=False, err=str(ex))
    x = s.x
    rn = float(np.max(np.abs(r(x))))
    at_edge = bool(np.any(np.abs(x - lo) < 1e-6) or np.any(np.abs(x - hi) < 1e-6))
    return dict(ok=True, x=x.tolist(), resid=rn, V=V_of(fun, x, wts), at_edge=at_edge, crit=bool(rn < 1e-8 and not at_edge))


def K3():
    W0, a = -1e-3, 0.5
    fun = lambda T: (W0 + np.exp(1j * a * T[0]), np.array([1j * a * np.exp(1j * a * T[0])]))
    wts = np.array([3.0])
    ystar = brentq(lambda y: W0 + np.exp(-a * y) * (1 + 2 * a * y / 3), 1, 60)
    rng_ = np.random.default_rng(1473)
    hits = []
    for _ in range(12):
        x0 = np.array([rng_.uniform(-1, 1), rng_.uniform(ystar - 3, ystar + 3)])
        r = find_crit(fun, x0, np.array([-3.0, 2.0]), np.array([3.0, 60.0]), wts)
        if r.get("crit"):
            H = hessian(fun, np.array(r["x"]), wts)
            r["hess_eigs"] = np.linalg.eigvalsh(H).tolist()
            hits.append(r)
    found = [h for h in hits if abs(h["x"][1] - ystar) < 1e-5 and abs(h["x"][0]) < 1e-5]
    ok = len(found) > 0 and found[0]["V"] < 0 and min(found[0]["hess_eigs"]) > 0
    return dict(y_expected=ystar, n_hits=len(hits), n_at_expected=len(found), V=found[0]["V"] if found else None,
                hess_eigs=found[0]["hess_eigs"] if found else None, pass_=bool(ok))


def rand_point(rng_, t0, spread=0.3):
    z = complex(t0) + spread * (rng_.uniform(-1, 1) + 1j * rng_.uniform(-1, 1))
    z = complex(z.real, max(z.imag, 0.3))
    xs = rng_.uniform(-2, 2, 3); ys = rng_.uniform(1, 30, 3)
    return np.array([z.real, *xs, z.imag, *ys])


def B(a1):
    rng_ = np.random.default_rng(147)
    cases = [("w1+w2", 1j, 0.0), ("w1", 0.5 + 0.5j, 0.0), ("w1", -0.5 + 0.5j, 0.0), ("w2", 1 + 1j, 0.0), ("w2", -1 + 1j, 0.0)]
    tuned = []
    for k in KEYS:
        for rw in a1["per_k"][k]["roots"]:
            tuned.append((k, complex(*rw["tau"]), complex(*rw["C_star"]), rw["valid_Im_ge_1"]))
    tuned_valid = [t for t in tuned if t[3]]
    tuned_extra = sorted([t for t in tuned if not t[3]], key=lambda t: -t[1].imag)[:3]   # extra, not pre-registered: the 3 highest outside validity
    for k, t, C, _ in tuned_valid + tuned_extra:
        cases.append((k, t, C))
    # way 1 numeric parts: identity, positivity, Euler
    ident, minV, euler, pos_only_at_susy = 0.0, np.inf, 0.0, True
    for (k, t0, C) in cases:
        for hname in ("1", "eta^-12"):
            fun = model(k, hname, C)
            for _ in range(20):
                x = rand_point(rng_, t0)
                V = V_of(fun, x); Vb, _ = V_bound(fun, x)
                ident = max(ident, abs(V - Vb) / max(abs(V), 1e-300)); minV = min(minV, V / max(abs(V), 1e-300))
                g = grad(fun, x)
                eu = sum(x[i] * g[i] + x[4 + i] * g[4 + i] for i in (1, 2, 3))
                euler = max(euler, abs(eu + 9 * V) / abs(V))
    # K4 teeth: add W0 = 0.01
    funb = model("w1+w2", "1", 0.0, W0=0.01)
    xb = rand_point(rng_, 1j)
    gb = grad(funb, xb); Vb = V_of(funb, xb)
    k4 = abs(sum(xb[i] * gb[i] + xb[4 + i] * gb[4 + i] for i in (1, 2, 3)) + 9 * Vb) / abs(Vb)
    log(f"B way1: identity {ident:.2e}, min V/|V| {minV:.3f}, Euler {euler:.2e}, K4 {k4:.2e}")
    # way 2: critical-point search
    out = []; ncrit = 0
    for ci, (k, t0, C) in enumerate(cases):
        for hname in ("1", "eta^-12"):
            fun = model(k, hname, C)
            lo = np.array([t0.real - 0.6, -3, -3, -3, max(0.25, t0.imag - 0.6), 1, 1, 1])
            hi = np.array([t0.real + 0.6, 3, 3, 3, t0.imag + 0.6, 30, 30, 30])
            res = []
            for _ in range(24):
                x0 = np.clip(rand_point(rng_, t0), lo + 1e-3, hi - 1e-3)
                res.append(find_crit(fun, x0, lo, hi))
            nc = sum(1 for r in res if r.get("crit") and r["V"] > 0)
            ncrit += nc
            out.append(dict(k=k, tau0=[t0.real, t0.imag], C=[complex(C).real, complex(C).imag], h=hname, n_starts=len(res),
                            n_crit_Vpos=nc, n_at_edge=sum(1 for r in res if r.get("at_edge")),
                            min_resid=min(r["resid"] for r in res if r.get("ok")), n_failed=sum(1 for r in res if not r.get("ok"))))
            log(f"B way2 case {ci} {k} tau0={t0:.4f} h={hname}: crit(V>0) {nc}, edge {out[-1]['n_at_edge']}/24, min resid {out[-1]['min_resid']:.2e}")
    # SUSY Minkowski line at tuned double zeros (record)
    susy = []
    for k, t, C, valid in tuned_valid + tuned_extra:
        fun = model(k, "1", C)
        x = np.array([t.real, 0.1, -0.3, 0.2, t.imag, 3.0, 7.0, 12.0])
        H = hessian(fun, x)
        ev = np.linalg.eigvalsh(H)
        susy.append(dict(k=k, tau=[t.real, t.imag], valid=valid, V=V_of(fun, x), grad_max=float(np.max(np.abs(grad(fun, x)))),
                         hess_eigs=ev.tolist(), n_flat=int(np.sum(np.abs(ev) < 1e-8 * max(1e-300, np.max(np.abs(ev)))))))
    w1ok = ident < 1e-10 and minV > 0 and euler < 1e-6 and k4 > 1e-3
    return dict(way1=dict(identity_rel=ident, min_V_over_absV=minV, euler_rel=euler, K4_euler_broken=k4, pass_=bool(w1ok)),
                way2=out, n_crit_Vpos=ncrit, susy_lines=susy, n_cases=len(cases),
                verdict="NO_NONSUSY_CRITICAL_POINT_IN_FRAMEWORK" if (w1ok and ncrit == 0) else ("NONSUSY_CRITICAL_FOUND" if ncrit else "UNDETERMINED"),
                pass_=bool(w1ok and ncrit == 0))


def main():
    t0 = time.time()
    log("start")
    res = {}
    res["K1"] = K1(); log(f"K1 pass={res['K1']['pass_']}")
    res["K2"] = K2(); log(f"K2 pass={res['K2']['pass_']}")
    res["K3"] = K3(); log(f"K3 pass={res['K3']['pass_']}")
    json.dump(res, open(os.path.join(HERE, "partial147.json"), "w"), indent=1, default=str)
    res["A1"] = A1(); log(f"A1 verdict {res['A1']['verdict']}")
    json.dump(res, open(os.path.join(HERE, "partial147.json"), "w"), indent=1, default=str)
    res["A2"] = A2(); log(f"A2 {res['A2']['tag']}")
    json.dump(res, open(os.path.join(HERE, "partial147.json"), "w"), indent=1, default=str)
    res["B"] = B(res["A1"]); log(f"B verdict {res['B']['verdict']}")
    ctrl = res["K1"]["pass_"] and res["K2"]["pass_"] and res["K3"]["pass_"]
    res["outcome_a"] = res["A1"]["verdict"] if ctrl else "UNDETERMINED"
    res["outcome_a_tag"] = res["A2"]["tag"]
    res["outcome_b"] = res["B"]["verdict"] if ctrl else "UNDETERMINED"
    res["originator"] = "Shawn Dykes"
    res["runtime_s"] = time.time() - t0
    json.dump(res, open(os.path.join(HERE, "results147.json"), "w"), indent=1, default=str)
    log(f"done outcome_a={res['outcome_a']} ({res['outcome_a_tag']}) outcome_b={res['outcome_b']} in {res['runtime_s']:.0f}s")
    return res


if __name__ == "__main__":
    main()
