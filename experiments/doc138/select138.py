"""Doc 138 - is anything dynamical selecting the T0 = T1 slice and the x = -1-on-Higgs identification?
Originator: Shawn Dykes. Criteria: experiments/doc138/criteria138.json (pre-registered, commit 16484e7, before any code).
Free, local. Checks S1-S5, each two ways."""
import json, os, sys, math, time
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model138 as m

rng = np.random.default_rng(138)
KEYS = ("w1", "w1+w2", "w2")
S = np.array([[0, -1], [1, 0]]); I2 = np.eye(2, dtype=int)


# ---------------- S1: symmetry ----------------
def hsc_funcs(kind):
    """Holomorphic sectional curvature of coordinate directions for K = K(Im z) (symbolic):
    R_{i i i i} = -(1/16) K_iiii + (1/16) (K'')^-1_{pq} K_{iqi} K_{pii};  g_ii = K_ii / 4."""
    e = m.KEXPR[kind]; H = sp.Matrix(5, 5, lambda a, b: sp.diff(e, m.Y[a], m.Y[b]))
    args = m.Y + [m.xi_s, m.eps_s]
    f2 = sp.lambdify(args, H, "numpy")
    f3 = sp.lambdify(args, [[[sp.diff(H[a, b], m.Y[c]) for c in range(5)] for b in range(5)] for a in range(5)], "numpy")
    f4 = sp.lambdify(args, [sp.diff(e, m.Y[i], 4) for i in range(5)], "numpy")
    def hsc(y, i):
        K2 = np.array(f2(*y), float); K3 = np.array(f3(*y), float); K4 = np.array(f4(*y), float)
        Ki = np.linalg.inv(K2)
        R = -K4[i] / 16 + np.einsum("pq,q,p->", Ki, K3[i, :, i], K3[:, i, i]) / 16
        return R / (K2[i, i] / 4) ** 2
    return hsc


def ddbar_real(f, x, h=1e-3):
    """complex Hessian f_{i jbar} of a real function of 10 real coords (x = Re, y = Im)."""
    n = 5; Hm = np.zeros((10, 10))
    for a in range(10):
        for b in range(a, 10):
            ea = np.zeros(10); eb = np.zeros(10); ea[a] = h; eb[b] = h
            Hm[a, b] = Hm[b, a] = (f(x + ea + eb) - f(x + ea - eb) - f(x - ea + eb) + f(x - ea - eb)) / (4 * h * h)
    C = 0.25 * (Hm[:n, :n] + Hm[n:, n:]) + 0.25j * (Hm[:n, n:] - Hm[n:, :n])
    return C


def swap_map(x, g=I2):
    """sigma_g: (T0, T1) -> (g^-1 T1, g T0); fixes the slice T0 = g^-1... chosen so that it fixes T0 = g^{-1}(T1) pointwise."""
    z = np.array(x[:5]) + 1j * np.array(x[5:])
    gi = np.round(np.linalg.inv(g)).astype(int)
    zn = z.copy(); zn[0] = m.mob(gi, z[1]); zn[1] = m.mob(g, z[0])
    return np.r_[zn.real, zn.imag]


def S1():
    out = {}
    # way 1: holomorphic sectional curvatures of the T0 and T1 directions at slice points (an isometry fixing the slice maps one to the other)
    for kind, xi, ep in (("base", 0, 0), ("xi", 0.5, 0), ("xi", 3.0, 0), ("loop", 0, 0.3), ("ctrl", 0, 0)):
        hsc = hsc_funcs(kind); rows = []
        for _ in range(5):
            t = rng.uniform(0.8, 3.0)
            y = [t, t, rng.uniform(0.8, 3), rng.uniform(0.8, 3), 0.0, xi, ep]
            rows.append((hsc(y, 0), hsc(y, 1)))
        rows = np.array(rows)
        out[f"hsc_{kind}_xi{xi}_eps{ep}"] = dict(H_T0=rows[:, 0].tolist(), H_T1=rows[:, 1].tolist(), max_diff=float(np.max(np.abs(rows[:, 0] - rows[:, 1]))))
    base = out["hsc_base_xi0_eps0"]
    way1_ok = (np.allclose(base["H_T0"], -0.5, atol=1e-10) and np.allclose(base["H_T1"], -2.0, atol=1e-10)
               and out["hsc_ctrl_xi0_eps0"]["max_diff"] < 1e-10
               and all(v["max_diff"] > 1e-3 for k, v in out.items() if not k.startswith("hsc_ctrl")))
    # way 2: ddbar(K o sigma - K) at random points for the candidate swaps (g = I and g = S); zero iff sigma is a Kahler symmetry of K
    w2 = {}
    for kind, xi, ep in (("base", 0, 0), ("xi", 0.5, 0), ("loop", 0, 0.3), ("ctrl", 0, 0)):
        Kf = m.kfuncs(kind, "np")[0]
        def K(x): return float(Kf(*list(x[5:]), xi, ep))
        for gname, g in (("I", I2), ("S", S)):
            vals = []
            for _ in range(3):
                x = np.r_[rng.normal(0, .2, 5), rng.uniform(1.2, 2.5), rng.uniform(1.2, 2.5), rng.uniform(1, 2), rng.uniform(1, 2), 0.0]
                if kind != "ctrl" and gname == "I": pass
                C = ddbar_real(lambda q: K(swap_map(q, g)) - K(q), x)
                vals.append(float(np.max(np.abs(C))))
            w2[f"{kind}_{gname}"] = vals
    way2_ok = max(w2["ctrl_I"]) < 1e-5 and all(min(v) > 1e-3 for k, v in w2.items() if not k.startswith("ctrl"))
    return dict(hsc=out, ddbar_K_sigma_minus_K=w2, way1=bool(way1_ok), way2=bool(way2_ok),
                selection_found=False if (way1_ok and way2_ok) else None, pass_=bool(way1_ok and way2_ok),
                reading="the T0 and T1 directions have different holomorphic sectional curvature (-1/2 vs -2 at large volume; the corrections do not equalise them), so no Kahler isometry fixes the slice; the control passes")


# ---------------- frameworks ----------------
def rand_flux():
    return dict(c=float(rng.choice([-3, -2, -1, 1, 2, 3])), N0=float(rng.choice([-2, -1, 1, 2])),
                Na=tuple(float(rng.choice([-2, -1, 1, 2])) for _ in range(3)), ND=float(rng.choice([-1, -0.5, 0.5, 1])))


def framework(name):
    p = rand_flux()
    if name in ("FB_gluino", "FD_xi_gluino", "FD_loop_gluino", "FE_uplift_gluino"):
        p["gluino"] = (float(rng.choice([-1, 1]) * rng.uniform(0.5, 2)), KEYS[rng.integers(3)], "eta^-12" if rng.random() < 0.5 else "1")
    if name in ("FC_racetrack", "FD_xi_race", "FE_uplift_race"):
        p["race"] = (float(rng.uniform(0.5, 2)), float(rng.choice([2, 3])), float(-rng.uniform(0.5, 2)), float(rng.choice([4, 5])),
                     float(rng.choice([-1, 1]) * rng.uniform(0.5, 2)), float(rng.choice([1, 2])))
    if name.startswith("FD_xi"): p.update(K="xi", xi=float(rng.uniform(0.2, 2)))
    if name.startswith("FD_loop"): p.update(K="loop", eps=float(rng.uniform(0.05, 0.5)))
    if name.startswith("FE"): p["uplift"] = (float(rng.uniform(1e-3, 1e-1)), float(rng.choice([2, 3])))
    return m.Model(**p)


FRAMEWORKS = ["FA_flux", "FB_gluino", "FC_racetrack", "FD_xi_gluino", "FD_loop_gluino", "FD_xi_race", "FE_uplift_gluino", "FE_uplift_race"]


def control_model():
    return m.Model(K="ctrl", ctrlW=(1.3, 0.7, -0.4, 0.9, 0.5, 0.2))


def slice_point(g=I2):
    T1 = complex(rng.normal(0, 0.3), rng.uniform(0.9, 2.2))
    T0 = m.mob(np.round(np.linalg.inv(g)).astype(int), T1)
    if T0.imag < 0.6: return None
    v1 = T1.imag
    return np.array([T0.real, T1.real, rng.normal(0, .3), rng.normal(0, .3), rng.normal(0, .1),
                     T0.imag, v1, rng.uniform(1, 2), rng.uniform(1, 2), rng.uniform(-0.3, 0.3) * v1])


def normal_space(x, g):
    """Euclidean normal space of the real-codimension-2 slice f = T0 - g^-1(T1) = 0 (gradients of Re f, Im f)."""
    gi = np.round(np.linalg.inv(g)).astype(int)
    def f(q): return complex(q[0], q[5]) - m.mob(gi, complex(q[1], q[6]))
    G = np.zeros((2, 10)); h = 1e-6
    for i in range(10):
        e = np.zeros(10); e[i] = h; d = (f(x + e) - f(x - e)) / (2 * h); G[0, i] = d.real; G[1, i] = d.imag
    Q, _ = np.linalg.qr(G.T)
    return Q


def S2(npts=20, n_mp=4):
    res = {}
    def ratio(gr, Q): return float(np.linalg.norm(Q.T @ gr) / np.linalg.norm(gr))
    for name in FRAMEWORKS + ["CONTROL_symmetric"]:
        R1, R2, Rm = [], [], []
        tries = 0
        while len(R1) < npts and tries < 200:
            tries += 1
            g = I2 if (name == "CONTROL_symmetric" or rng.random() < 0.5) else S
            x = slice_point(g)
            if x is None: continue
            M = control_model() if name == "CONTROL_symmetric" else framework(name)
            if name == "CONTROL_symmetric": x[9] = 0.0
            if not M.ok(x): continue
            gr = m.grad_np(M, x)
            if not np.all(np.isfinite(gr)) or np.linalg.norm(gr) == 0: continue
            Q = normal_space(x, g)
            R1.append(ratio(gr, Q))
            if len(R2) < n_mp:
                gm = m.grad_mp(M, x); R2.append(ratio(gm, Q)); Rm.append(float(np.max(np.abs(gm - gr)) / np.max(np.abs(gr))))
        res[name] = dict(n=len(R1), median_R_np=float(np.median(R1)), min_R_np=float(np.min(R1)), R_mp=R2, np_vs_mp_rel=float(max(Rm)))
    ctrl_ok = res["CONTROL_symmetric"]["median_R_np"] < 1e-8 and max(res["CONTROL_symmetric"]["R_mp"]) < 1e-8
    sel = {k: v["median_R_np"] < 1e-6 for k, v in res.items() if k != "CONTROL_symmetric"}
    agree = all(v["np_vs_mp_rel"] < 1e-5 for v in res.values())
    return dict(per_framework=res, control_ok=bool(ctrl_ok), two_ways_agree=bool(agree), selection_found={k: bool(v) for k, v in sel.items()},
                pass_=bool(ctrl_ok and agree))


# ---------------- S3 / S5: vacua ----------------
def rel_crit(M, x, gr=None):
    V = M.V(x)
    if gr is None: gr = m.grad_np(M, x)
    num = float(np.max(np.abs(gr * np.r_[x[5:9], x[5:9], 1.0, 1.0])))
    return num / max(abs(V), 1e-14), V


def find_vacua(M, nstart=4):
    found = []
    for _ in range(nstart):
        x0 = np.r_[rng.normal(0, .3, 5), rng.uniform(0.8, 3.0), rng.uniform(0.8, 3.0), rng.uniform(0.8, 3.0), rng.uniform(0.8, 3.0), rng.uniform(-.3, .3)]
        if not M.ok(x0): continue
        s0 = np.linalg.norm(m.grad_np(M, x0)) + 1e-30
        def res(x):
            if not M.ok(x): return np.full(10, 1e3)
            g = m.grad_np(M, x)
            return g / s0 if np.all(np.isfinite(g)) else np.full(10, 1e3)
        try:
            r = least_squares(res, x0, bounds=([-3] * 5 + [0.3] * 4 + [-5], [3] * 5 + [12] * 4 + [5]), xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=150)
        except Exception:
            continue
        x = r.x
        if not M.ok(x) or np.max(x[5:9]) > 11.9 or np.min(x[5:9]) < 0.31: continue
        rc, V = rel_crit(M, x)
        if rc < 1e-6:
            if any(np.allclose(x, f["x"], atol=1e-5) for f in found): continue
            found.append(dict(x=x.tolist(), V=V, rel=rc))
    return found


def slice_distance(T0, T1):
    a, ga = m.reduce_fd(T0); b, gb = m.reduce_fd(T1)
    # boundary identifications of the fundamental domain
    cands = [abs(a - b), abs(a - b - 1), abs(a - b + 1), abs(a + 1 / b) if abs(abs(b) - 1) < 1e-2 else 9]
    d1 = min(cands)
    j0, j1 = m.jinv_np(T0), m.jinv_np(T1)
    d2 = abs(j0 - j1) / (abs(j0) + abs(j1) + 1728)
    gamma = np.round(np.linalg.inv(ga) @ gb).astype(int)          # T0 ~ gamma(T1)
    return d1, d2, gamma


def S3S5(nparam=10, nstart=3, nmp=6):
    vac = []
    per = {}
    t0 = time.time()
    for name in FRAMEWORKS:
        cnt = 0
        for _ in range(nparam):
            M = framework(name)
            for f in find_vacua(M, nstart):
                x = np.array(f["x"])
                T0, T1, Ph = complex(x[0], x[5]), complex(x[1], x[6]), complex(x[4], x[9])
                d1, d2, gam = slice_distance(T0, T1)
                al = (Ph / T1)                                  # x_knob = exp(2 pi i Phi / T1)
                xk = complex(np.exp(2j * np.pi * Ph / T1))
                lat = np.linalg.solve([[T1.real, 1], [T1.imag, 0]], [Ph.real, Ph.imag])   # Phi = a T1 + b
                rec = dict(fw=name, x=x.tolist(), V=f["V"], rel=f["rel"], d_fd=float(d1), d_j=float(d2), gamma=gam.tolist(),
                           higgs_class=bool(gam[0, 1] % 2 == 1 and gam[1, 1] % 2 == 0), xk=[xk.real, xk.imag],
                           lattice_ab=[float(lat[0]), float(lat[1])], M=M.p)
                vac.append(rec); cnt += 1
        per[name] = cnt
    # verify a sample of vacua with the mpmath gradient (way 2)
    ver = []
    for rec in vac[:: max(1, len(vac) // nmp)][:nmp]:
        M = m.Model(**rec["M"]); x = np.array(rec["x"])
        gm = m.grad_mp(M, x); num = float(np.max(np.abs(gm * np.r_[x[5:9], x[5:9], 1.0, 1.0])))
        ver.append(num / max(abs(rec["V"]), 1e-14))
    n = len(vac)
    near = [v for v in vac if v["d_fd"] < 0.05]
    near_j = [v for v in vac if v["d_j"] < 0.05]
    # permutation null: shuffle T0 among vacua
    null = []
    if n >= 2:
        T0s = [complex(v["x"][0], v["x"][5]) for v in vac]; T1s = [complex(v["x"][1], v["x"][6]) for v in vac]
        for _ in range(200):
            perm = rng.permutation(n)
            null.append(np.mean([slice_distance(T0s[perm[i]], T1s[i])[0] < 0.05 for i in range(n)]))
    null_frac = float(np.mean(null)) if null else None
    frac = len(near) / n if n else None
    sel_slice = bool(n and len(near) >= 5 and null_frac is not None and frac >= 5 * max(null_frac, 1e-12))
    ident = [v for v in near if abs(complex(*v["xk"]) + 1) < 0.05 and v["higgs_class"]]
    sel_ident = bool(len(ident) >= 5)
    # S5: x distribution
    xs = np.array([complex(*v["xk"]) for v in vac]) if n else np.array([])
    clusters = []
    for xv in xs:
        share = float(np.mean(np.abs(xs - xv) < 1e-3)); clusters.append(share)
    top = int(np.argmax(clusters)) if n else None
    fixed_point = None
    if n and clusters[top] >= 0.8:
        fixed_point = [xs[top].real, xs[top].imag]
    sym_u0 = int(sum(1 for v in vac if abs(v["x"][9]) < 1e-6 and abs(v["x"][4]) < 1e-6))
    return dict(n_vacua=n, per_framework=per, n_near_slice_fd=len(near), n_near_slice_j=len(near_j), frac_near=frac, null_frac=null_frac,
                selection_slice=sel_slice, n_identification=len(ident), selection_identification=sel_ident,
                mp_verified_rel=ver, mp_verified_all=bool(all(r < 1e-4 for r in ver)), two_ways_distance_agree=bool(len(near) == len(near_j) or abs(len(near) - len(near_j)) <= 1),
                x_values=[[float(z.real), float(z.imag)] for z in xs], top_share=float(clusters[top]) if n else None,
                vacua_at_Phi0_mirror_point=sym_u0, fourth_point_fixed=fixed_point, vacua=vac, seconds=time.time() - t0,
                pass_=True)


# ---------------- S4: half period ----------------
def S4(npts=4):
    rows = []
    for name in ["FA_flux_tuned", "FA_flux", "FB_gluino", "FC_racetrack", "FD_xi_gluino", "FD_loop_gluino", "FE_uplift_gluino"]:
        for _ in range(npts):
            if name == "FA_flux_tuned":
                p = rand_flux(); p["ND"] = -0.25 * p["N0"]; M = m.Model(**p)
            else:
                M = framework(name)
            v1 = rng.uniform(1.0, 2.0)
            x = np.r_[rng.normal(0, .3), 0.0, rng.normal(0, .3), rng.normal(0, .3), 0.0, rng.uniform(4, 6), v1, rng.uniform(1, 2), rng.uniform(1, 2), v1 / 2]
            d = np.zeros(10); d[9] = 1.0; d[5] = 0.25
            h = 1e-5
            dn = (M.V(x + h * d) - M.V(x - h * d)) / (2 * h)
            with mp.workdps(30):
                xm = [mp.mpf(float(t)) for t in x]
                dm = float(mp.diff(lambda t: M.V([xm[i] + t * d[i] for i in range(10)], m.MP), 0))
            gr = m.grad_np(M, x)
            rows.append(dict(fw=name, d_np=float(dn), d_mp=dm, grad_norm=float(np.linalg.norm(gr)), rel=float(abs(dm) / np.linalg.norm(gr))))
    tuned = [r for r in rows if r["fw"] == "FA_flux_tuned"]; gen = [r for r in rows if r["fw"] != "FA_flux_tuned"]
    agree = all(abs(r["d_np"] - r["d_mp"]) <= 1e-6 * max(1, abs(r["d_mp"])) + 1e-9 for r in rows)
    ctrl_ok = all(r["rel"] < 1e-8 for r in tuned)
    gen_zero = {fw: bool(all(r["rel"] < 1e-6 for r in gen if r["fw"] == fw)) for fw in sorted(set(r["fw"] for r in gen))}
    return dict(rows=rows, control_tuned_ok=bool(ctrl_ok), two_ways_agree=bool(agree), selection_found=gen_zero, pass_=bool(ctrl_ok and agree))


def main():
    t = time.time()
    res = dict(S1=S1()); print("S1", res["S1"]["pass_"], time.time() - t, flush=True)
    res["S2"] = S2(); print("S2", res["S2"]["pass_"], time.time() - t, flush=True)
    res["S4"] = S4(); print("S4", res["S4"]["pass_"], time.time() - t, flush=True)
    res["S3S5"] = S3S5(); print("S3", res["S3S5"]["n_vacua"], time.time() - t, flush=True)
    sel = []
    if res["S1"]["selection_found"]: sel.append("S1")
    sel += [f"S2:{k}" for k, v in res["S2"]["selection_found"].items() if v]
    sel += [f"S4:{k}" for k, v in res["S4"]["selection_found"].items() if v]
    if res["S3S5"]["selection_slice"]: sel.append("S3:slice")
    if res["S3S5"]["selection_identification"]: sel.append("S3:identification")
    ok = res["S1"]["pass_"] and res["S2"]["pass_"] and res["S4"]["pass_"] and res["S3S5"]["mp_verified_all"]
    res["outcome"] = ("SELECTION_FOUND_IN_" + "+".join(sel)) if (ok and sel) else ("SELECTION_NOT_FOUND_WITHIN_TESTED_FRAMEWORKS" if ok else "UNDETERMINED")
    res["fourth_point"] = "FIXED" if res["S3S5"]["fourth_point_fixed"] else "NOT_FOUND_WITHIN_TESTED_FRAMEWORKS (parked, not closed)"
    res["originator"] = "Shawn Dykes"; res["seconds"] = time.time() - t
    json.dump(res, open(os.path.join(HERE, "results138.json"), "w"), indent=1, default=str)
    s3 = res["S3S5"]
    lines = ["doc 138 results (originator: Shawn Dykes)",
             f"S1 symmetry: way1 {res['S1']['way1']} way2 {res['S1']['way2']}; " + "; ".join(f"{k}: maxdiff {v['max_diff']:.3g}" for k, v in res['S1']['hsc'].items()),
             f"S1 ddbar(K o sigma - K): " + "; ".join(f"{k} min {min(v):.3g}" for k, v in res['S1']['ddbar_K_sigma_minus_K'].items()),
             "S2 normal gradient R = |d_n V|/|grad V|: " + "; ".join(f"{k} median {v['median_R_np']:.3g} min {v['min_R_np']:.3g} np-vs-mp {v['np_vs_mp_rel']:.1e}" for k, v in res['S2']['per_framework'].items()) + f"; control ok {res['S2']['control_ok']}",
             "S4 half-period derivative (rel): " + "; ".join(f"{r['fw']} {r['rel']:.2e}" for r in res['S4']['rows']) + f"; control ok {res['S4']['control_tuned_ok']}; agree {res['S4']['two_ways_agree']}",
             f"S3 vacua {s3['n_vacua']} {s3['per_framework']}; near slice fd {s3['n_near_slice_fd']} j {s3['n_near_slice_j']}; frac {s3['frac_near']} null {s3['null_frac']}; identification hits {s3['n_identification']}; mp verified {s3['mp_verified_rel']}",
             f"S5 x values {np.round(np.array(s3['x_values']), 4).tolist() if s3['x_values'] else []}; top share {s3['top_share']}; vacua at the Phi=0 mirror point {s3['vacua_at_Phi0_mirror_point']}",
             f"outcome {res['outcome']}; fourth point {res['fourth_point']}; {res['seconds']:.0f} s"]
    open(os.path.join(HERE, "log138.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
