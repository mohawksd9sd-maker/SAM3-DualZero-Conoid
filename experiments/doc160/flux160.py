"""Doc 160: why the doc 158 x = -1 matter-vev points vanish in supergravity, and the minimal change test.
Originator: Shawn Dykes. Free, local, 2 BLAS threads. Usage: flux160.py part <name> | flux160.py all"""
import json, os, sys, math, time
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sugra160 as S

NS, NST = 60, 30
VARS = ["V0", "V1", "V2", "V3", "V4", "V5", "C3_V1", "C3_V2", "V3s"]


def joint_pinned_codim(model, x, complex_c):
    """codim in flux space of fluxes admitting a SUSY matter-vev solution with y/L = 1/2: flux block rank of the null space of [dF; d(y/L)]."""
    phi0 = np.r_[model.c.real, model.N0, model.Na, model.ND] if not complex_c else np.r_[model.c.real, model.N0, model.Na, model.ND, model.c.imag]
    def make(phi):
        c = phi[0] + (1j * phi[6] if complex_c else 0)
        return S.Model(c=c, N0=phi[1], Na=phi[2:5], ND=phi[5], img=model.img, a=model.a, xi=model.xi)
    def f(w):
        return np.r_[make(w[16:]).res(w[:16]), w[12] / w[9] - 0.5]
    w0 = np.r_[x, phi0]; n = len(w0); J = np.zeros((len(f(w0)), n))
    for i in range(n):
        h = 1e-6 * max(1.0, abs(w0[i])); e = np.zeros(n); e[i] = h
        J[:, i] = (f(w0 + e) - f(w0 - e)) / (2 * h)
    Sv = np.linalg.svd(J)[1]; Vt = np.linalg.svd(J)[2]; rk = int((Sv > 1e-7).sum()); Nsp = Vt[rk:].T   # absolute gap threshold (relative 1e-6 mis-ranked ill-conditioned points, see doc)
    r_flux = int(np.linalg.matrix_rank(Nsp[16:, :], tol=1e-6)) if Nsp.shape[1] else 0
    return dict(n_flux=len(phi0), flux_rank=r_flux, codim=len(phi0) - r_flux)


def run_variant(name):
    rng = np.random.default_rng({"V0": 160, "V1": 161, "V2": 162, "V3": 163, "V4": 164, "V5": 165, "C3_V1": 166, "C3_V2": 167, "V3s": 168}[name])
    base = name.split("_")[-1] if name.startswith("C3") else name
    img = not name.startswith("C3")
    rows = []; tot = dict(n_samples=0, samples_with_sol=0, n_sol=0, pos_half=0, pos_zero=0, pos_other=0, other=set(), codims=[])
    for s in range(NS):
        if base == "V0": m = S.Model(ND=1.0, img=img)
        else:
            kw = S.sample_fluxes(rng, base); m = S.Model(img=img, **kw)
        if base == "V0" and s >= 5: break
        sols = S.solve(m, rng, NST if base != "V0" else 60, nfev=90)
        d = S.describe(sols); tot["n_samples"] += 1
        if d["n"]:
            tot["samples_with_sol"] += 1; tot["n_sol"] += d["n"]
            for k in ("pos_half", "pos_zero", "pos_other"): tot[k] += d[k]
            tot["other"].update(d["other_positions"])
            if len(tot["codims"]) < 4 and base != "V0":
                x = sols[0]; cc = base == "V5"
                tot["codims"].append(dict(position=S.position(x), jac_free_codim=S.joint_codim(m, x, cc)))
        if base == "V0":
            # doc 158 M4d / doc 131 J4 check: with require_q False, Phi = 0, q = 0 only
            qs = S.solve(m, rng, 20, require_q=False, nfev=90)
            tot["v0_all_solutions"] = len(qs)
            tot["v0_max_abs_Phi"] = float(max((abs(complex(x[4], x[12])) for x in qs), default=0.0))
            tot["v0_max_abs_Q"] = float(max((np.max(abs(x[5:8] + 1j * x[13:16])) for x in qs), default=0.0))
    tot["other"] = sorted(tot["other"])[:8]
    tot["fraction_with_matter_vev"] = tot["samples_with_sol"] / max(tot["n_samples"], 1)
    json.dump(tot, open(os.path.join(HERE, f"part_{name}.json"), "w"), indent=1)
    return tot


# ---------- Q1 / Q3 / controls ----------
def global_fixed_T():
    rng = np.random.default_rng(1601); T = 0.3 + 2.0j; ND = 1.0; out = []
    for _ in range(40):
        def res(v):
            P = complex(v[0], v[1]); q = complex(v[2], v[3]); M = q**3
            Y, YP, _ = S.Yfun(P, T)
            f = np.array([2 * ND * P / T + YP * M, 3 * Y * q * q]); return np.r_[f.real, f.imag]
        r = least_squares(res, np.r_[rng.uniform(-1, 3), rng.uniform(-.5, 2.5), rng.normal(0, 1.5, 2)], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        if np.max(np.abs(r.fun)) < 1e-10 and abs(complex(r.x[2], r.x[3])) > 1e-4: out.append((complex(r.x[0], r.x[1]), complex(r.x[2], r.x[3])))
    pos = sorted(set(round((P.imag / T.imag) % 1.0, 6) for P, q in out))
    zero = math.pi / 2 + T / 2
    return dict(n_matter_vev=len(out), positions=pos, theta_zero=[zero.real, zero.imag], min_dist_to_zero_lattice=min(abs(((P - zero) / math.pi + 0j).real - round(((P - zero) / math.pi).real)) + abs(((P - zero)).imag - T.imag * round((P - zero).imag / T.imag)) for P, q in out) if out else None)


def global_dynamic_T():
    rng = np.random.default_rng(1602); rows = []
    for s in range(20):
        Na1, ND = rng.uniform(.3, 2), rng.uniform(.3, 2); sols = []
        def res(v):
            T = complex(v[0], v[1]); P = complex(v[2], v[3]); q = complex(v[4], v[5]); M = q**3
            if T.imag < 0.3: return np.full(6, 1e3)
            Y, YP, YT = S.Yfun(P, T)
            f = np.array([Na1 - ND * P * P / T**2 + YT * M, 2 * ND * P / T + YP * M, 3 * Y * q * q]); return np.r_[f.real, f.imag]
        for _ in range(40):
            v0 = np.r_[rng.normal(0, .8), rng.uniform(.4, 2.5), rng.uniform(-1, 3), rng.uniform(-.5, 3), rng.normal(0, 1.2, 2)]
            r = least_squares(res, v0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
            if np.max(np.abs(r.fun)) < 1e-10 and abs(complex(r.x[4], r.x[5])) > 1e-4 and r.x[1] > 0.3: sols.append(r.x)
        # way 2: analytic reduction h(T) = Na1 - ND Phi*^2/T^2 + Y_T M, Phi* = pi/2 + T/2, M = -2 ND Phi*/(T Y')
        def hres(v):
            T = complex(v[0], v[1])
            if T.imag < 0.3: return np.full(2, 1e3)
            P = math.pi / 2 + T / 2; Y, YP, YT = S.Yfun(P, T); M = -2 * ND * P / (T * YP)
            h = Na1 - ND * P * P / T**2 + YT * M; return np.array([h.real, h.imag])
        roots = []
        for _ in range(60):
            r = least_squares(hres, np.r_[rng.normal(0, .8), rng.uniform(.4, 2.5)], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
            if np.max(np.abs(r.fun)) < 1e-11 and r.x[1] > 0.3: roots.append(complex(round(r.x[0], 7), round(r.x[1], 7)))
        roots = sorted(set(roots), key=lambda z: (z.imag, z.real))
        T1s = sorted(set(complex(round(x[0], 6), round(x[1], 6)) for x in sols), key=lambda z: (z.imag, z.real))
        pos = sorted(set(round((x[3] / x[1]) % 1.0, 6) for x in sols))
        rows.append(dict(Na1=Na1, ND=ND, n_direct=len(sols), T1_direct=[[z.real, z.imag] for z in T1s[:4]], positions=pos, T1_reduced_roots=[[z.real, z.imag] for z in roots[:4]],
                         agree=bool(all(any(abs(t - r2) < 1e-4 for r2 in roots) for t in T1s) and len(T1s) > 0 or (len(T1s) == 0))))
    nsol = sum(1 for r in rows if r["n_direct"] > 0)
    return dict(samples=len(rows), samples_with_matter_vev=nsol, all_positions_half=bool(all(r["positions"] == [0.5] for r in rows if r["n_direct"])), all_agree=bool(all(r["agree"] for r in rows)), rows=rows[:6])


def symmetric_loci():
    """way 1 for V2: F_Phi vanishes identically on the fixed locus Phi = T1/2 (and Phi = 0); not in V1."""
    rng = np.random.default_rng(1603); out = {}
    for var in ("V1", "V2"):
        errs = {"half": 0.0, "zero": 0.0}
        for _ in range(30):
            kw = S.sample_fluxes(rng, var); m = S.Model(**kw); x = S.start(rng)
            for lab, fac in (("half", 0.5), ("zero", 0.0)):
                z = x[:8] + 1j * x[8:]; z[4] = fac * z[1]; xx = np.r_[z.real, z.imag]
                if not m.ok(xx): continue
                f, W, Y, Z = m.F(xx); errs[lab] = max(errs[lab], abs(f[4]))
                if lab == "half": errs["half_odd_FPhi_plus_k_FT0"] = max(errs.get("half_odd_FPhi_plus_k_FT0", 0.0), abs(f[4] + S.K_OPEN * f[0]))
        out[var] = errs
    # restricted solves on the fixed loci in V2 (way 2): unknown other 14 real
    res = {}
    for lab, fac in (("half", 0.5), ("zero", 0.0)):
        n = 0; pos = set(); tries = 0
        for s in range(30):
            kw = S.sample_fluxes(rng, "V2"); m = S.Model(**kw)
            for _ in range(15):
                tries += 1; x0 = S.start(rng); z0 = x0[:8] + 1j * x0[8:]
                def build(v):
                    z = (v[:8] + 1j * v[8:]).copy(); z[4] = fac * z[1]; return np.r_[z.real, z.imag]
                def rr(v):
                    xx = build(v)
                    if not m.ok(xx): return np.full(16, 1e3)
                    return m.res(xx)
                v0 = np.r_[z0.real, z0.imag]
                r = least_squares(rr, v0, method="trf", xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400)
                xx = build(r.x); zz = xx[:8] + 1j * xx[8:]
                if m.ok(xx) and np.max(np.abs(m.res(xx))) < 1e-9 and np.all(abs(zz[5:8]) > 1e-3):
                    n += 1; pos.add(round(S.position(xx), 6))
        res[lab] = dict(n_solutions=n, positions=sorted(pos), tries=tries)
    return dict(F_Phi_on_fixed_locus=out, restricted_V2=res)


def theta_route():
    """Q1: matter-vev points with y/L = 1/2 from the theta zero need W = 0 and N0 = Na2 = Na3 = 0. Joint solve (complex c, all fluxes free) with pin y/L = 1/2."""
    rng = np.random.default_rng(1604); found = []
    def make(phi): return S.Model(c=phi[0] + 1j * phi[6], N0=phi[1], Na=phi[2:5], ND=phi[5])
    for _ in range(60):
        x0 = S.start(rng); phi0 = np.r_[rng.uniform(-3, 3), rng.uniform(.3, 2), rng.uniform(.3, 2, 3), rng.uniform(.3, 2), rng.uniform(-3, 3)]
        z0 = x0[:8] + 1j * x0[8:]; z0[4] = z0[4].real + 0.5j * z0[1].imag; x0 = np.r_[z0.real, z0.imag]
        def f(w):
            m = make(w[16:]); xx = w[:16]
            if not m.ok(xx): return np.full(17, 1e3)
            return np.r_[m.res(xx), xx[12] / xx[9] - 0.5]
        r = least_squares(f, np.r_[x0, phi0], method="trf", xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=600)
        xx = r.x[:16]; zz = xx[:8] + 1j * xx[8:]
        if np.max(np.abs(r.fun)) < 1e-9 and np.all(abs(zz[5:8]) > 1e-3):
            m = make(r.x[16:]); f_, W, Y, Z = m.F(xx)
            found.append(dict(phi=r.x[16:].tolist(), absW=float(abs(W)), absY=float(abs(Y)), N0=float(r.x[17]), Na2=float(r.x[19]), Na3=float(r.x[20]), x=xx))
    out = dict(n_found=len(found))
    if found:
        out["max_absW"] = max(q["absW"] for q in found); out["max_absY"] = max(q["absY"] for q in found)
        out["frac_W_zero"] = sum(1 for q in found if q["absW"] < 1e-7) / len(found)
        out["frac_N_zero"] = sum(1 for q in found if max(abs(q["N0"]), abs(q["Na2"]), abs(q["Na3"])) < 1e-6) / len(found)
        # codim at some points
        cds = []
        for q in found[:4]:
            phi = np.array(q["phi"]); m = make(phi)
            cds.append(joint_pinned_codim(m, q["x"], True))
        out["pinned_codims"] = cds
    # way 1 forced relations: impose N0 = Na2 = Na3 = 0 and compare success
    return out, found


def planted():
    """C2: planted tuned solution: fluxes (complex c) and moduli solved jointly with pin; then fluxes fixed and the moduli re-found from a nearby start."""
    out, found = theta_route()
    ok = 0; ok2 = 0; n = 0
    rng = np.random.default_rng(1605)
    for q in found[:6]:
        phi = np.array(q["phi"]); m = S.Model(c=phi[0] + 1j * phi[6], N0=phi[1], Na=phi[2:5], ND=phi[5]); x = q["x"]
        x0 = x + rng.normal(0, 1e-3, 16); r = least_squares(m.res, x0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        n += 1; ok += int(np.max(np.abs(r.fun)) < 1e-10 and np.max(np.abs(r.x - x)) < 1e-5)
        zz, z2 = x[:8] + 1j * x[8:], r.x[:8] + 1j * r.x[8:]
        inv = np.max(np.abs(np.r_[x[8:13] - r.x[8:13], abs(zz[5:]) - abs(z2[5:]), abs(np.prod(zz[5:]) - np.prod(z2[5:]))]))
        ok2 += int(np.max(np.abs(r.fun)) < 1e-10 and inv < 1e-6)
    return dict(n_planted=n, recovered=ok, recovered_up_to_flat_directions_post_hoc=ok2), out


def kahler_and_dterm_lemma():
    """way 1 numerics for V3/V4: at Y = 0 (theta zero) with q != 0, F_Q = Z conj(Q_i) W: nonzero unless W = 0, for any Z; D-terms need unequal |Q| only if xi != 0."""
    rng = np.random.default_rng(1606); worst = 1e9
    for _ in range(50):
        T1 = rng.uniform(-.5, .5) + 1j * rng.uniform(.5, 2); P = math.pi / 2 + T1 / 2
        m = S.Model(c=rng.normal() + 1j * rng.normal(), N0=1, Na=(.5, .6, .7), ND=.8, a=rng.uniform(0, 1, 4))
        x = S.start(rng); z = x[:8] + 1j * x[8:]; z[1] = T1; z[4] = P; x = np.r_[z.real, z.imag]
        if not m.ok(x): continue
        f, W, Y, Z = m.F(x)
        pred = Z * np.conj(z[5:8]) * W + 0  # F_Q at Y=0 is exactly K_Q W (Y q q term has Y = 0)
        worst = min(worst, 0.0) if False else worst
        err = np.max(np.abs(f[5:8] - pred)); worst = err if worst == 1e9 else max(worst, err)
    return dict(max_abs_FQ_minus_KQ_W_at_Y_zero=float(worst))


def pinned_family(variant, nsamples=8):
    """way 2 for 'only with tuning': start from generic matter-vev solutions, add the pin y/L = 1/2 and free the fluxes (real c: 6 flux
    parameters); report how many flux directions survive (pinned codim), |Y| and |W| at the pinned points."""
    rng = np.random.default_rng({"V1": 1701, "V2": 1702, "V5": 1705}[variant]); cc = variant == "V5"; out = []
    for _ in range(nsamples):
        kw = S.sample_fluxes(rng, variant); m = S.Model(**kw); sols = S.solve(m, rng, 20, nfev=90)
        if not sols: continue
        x0 = sols[0]; phi0 = np.r_[m.c.real, m.N0, m.Na, m.ND] if not cc else np.r_[m.c.real, m.N0, m.Na, m.ND, m.c.imag]
        def mk(phi):
            c = phi[0] + (1j * phi[6] if cc else 0)
            return S.Model(c=c, N0=phi[1], Na=phi[2:5], ND=phi[5])
        def f(w):
            mm = mk(w[16:]); xx = w[:16]
            if not mm.ok(xx): return np.full(17, 1e3)
            return np.r_[mm.res(xx), xx[12] / xx[9] - 0.5]
        r = least_squares(f, np.r_[x0, phi0], method="trf", xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=800)
        xx = r.x[:16]; zz = xx[:8] + 1j * xx[8:]
        if np.max(np.abs(r.fun)) < 1e-9 and np.all(abs(zz[5:8]) > 1e-3):
            mm = mk(r.x[16:]); fq, W, Y, Z = mm.F(xx)
            rel = abs(mm.ND + S.K_OPEN * mm.N0) / max(abs(mm.ND), 1e-9)
            out.append(dict(codim=joint_pinned_codim(mm, xx, cc), absY=float(abs(Y)), absW=float(abs(W)), relation_ND_eq_minus_kN0_residual=float(rel),
                            theta_zero_route=bool(abs(Y) < 1e-6), N0=float(mm.N0), Na2=float(mm.Na[1]), Na3=float(mm.Na[2])))
    return dict(variant=variant, n_pinned_points=len(out), points=out)


def homotopy_checks():
    """way 2 for V3/V4 negatives: track a generic V1 solution while switching on the Kahler weights / FI constants (guards against a solver false negative)."""
    rng = np.random.default_rng(1801); out = {}
    def track(kwf, steps=40):
        kw = S.sample_fluxes(rng, "V1"); m0 = S.Model(**kw); sols = S.solve(m0, rng, 20, nfev=90)
        if not sols: return None
        x = sols[0]; best = 0.0
        for t in np.linspace(0, 1, steps + 1)[1:]:
            m = S.Model(**kw, **kwf(t))
            r = least_squares(m.res, x, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
            if np.max(np.abs(r.fun)) < 1e-9 and m.ok(r.x) and np.all(abs((r.x[:8] + 1j * r.x[8:])[5:8]) > 1e-3): x = r.x; best = float(t)
            else: break
        return dict(max_t_reached=best, position_end=S.position(x))
    atg = np.array([.3, .5, .7, .4]); xi = np.array([.3, -.2])
    out["kahler_weights_up_to_(0.3,0.5,0.7,0.4)"] = [track(lambda t: dict(a=t * atg)) for _ in range(6)]
    out["FI_up_to_(0.3,-0.2)"] = [track(lambda t: dict(xi=t * xi)) for _ in range(6)]
    return out


def cut_robustness():
    """post hoc: do the V1/V2 position statistics survive discarding solutions with small Im T_i (image-sum and SUGRA validity)?"""
    out = {}
    for var, seed in (("V1", 161), ("V2", 162)):
        rng = np.random.default_rng(seed); mins = []; poss = []
        for s_ in range(12):
            m = S.Model(**S.sample_fluxes(rng, var)); sols = S.solve(m, rng, 30, nfev=90)
            for x in sols: mins.append(float(min(x[9:12]))); poss.append(S.position(x))
        mins = np.array(mins); poss = np.array(poss); rec = {}
        for cut in (0.05, 0.3, 0.5):
            k = mins > cut; p = poss[k]; half = int((abs(p - .5) < 1e-8).sum()); zero = int(((p < 1e-8) | (p > 1 - 1e-8)).sum())
            rec[str(cut)] = dict(n=int(k.sum()), half=half, zero=zero, other=int(len(p) - half - zero))
        out[var] = dict(n_total=len(mins), min_ImT_median=float(np.median(mins)), by_cut=rec)
    return out


def main_all():
    t0 = time.time(); parts = {}
    for v in VARS:
        parts[v] = json.load(open(os.path.join(HERE, f"part_{v}.json")))
    hm = homotopy_checks(); cr = cut_robustness(); pf = {v: pinned_family(v) for v in ('V1', 'V2', 'V5')}; c1 = global_fixed_T(); q3 = global_dynamic_T(); sym = symmetric_loci(); pl, route = planted(); lem = kahler_and_dterm_lemma()
    ctrl = dict(
        C1=bool(c1["n_matter_vev"] > 0 and c1["positions"] == [0.5]),
        C2=bool(pl["n_planted"] > 0 and pl["recovered"] == pl["n_planted"]),
        C3=bool(parts["C3_V1"]["pos_half"] == 0 and parts["C3_V2"]["pos_half"] == 0),
        C4=bool(parts["V0"]["v0_all_solutions"] > 0 and parts["V0"]["v0_max_abs_Phi"] < 1e-5 and parts["V0"]["n_sol"] == 0))
    def label(p, name):
        f = p["fraction_with_matter_vev"]
        if p["n_sol"] == 0: return "X_MINUS1_NOT_FOUND (no matter-vev SUSY point at all)"
        if p["pos_other"] == 0 and p["pos_half"] > 0 and p["pos_zero"] == 0 and f >= 0.2: return "X_MINUS1_FORCED"
        if p["pos_half"] > 0: return "POSITION_NOT_PINNED (y/L = 1/2 together with other positions)"
        return ("X_MINUS1_NOT_FOUND; matter-vev points exist for %.0f%% of flux samples: %d solutions at y/L = 0 (x = +1) and %d at generic positions (POSITION_GENERIC); none at y/L = 1/2"
                % (100 * f, p["pos_zero"], p["pos_other"]))
    labels = {k: label(v, k) for k, v in parts.items() if not k.startswith("C3") and k != "V0"}
    t = pl, route
    res = dict(doc="160", originator="Shawn Dykes", P1_post_hoc_C2_flat_direction_version=bool(pl["recovered_up_to_flat_directions_post_hoc"] == pl["n_planted"] and ctrl["C1"] and ctrl["C3"] and ctrl["C4"]), parts=parts, C1_global_fixed_T=c1, Q3_global_dynamic_T=q3, symmetric_loci=sym, theta_route=route, planted_C2=pl,
               kahler_lemma=lem, pinned_family=pf, homotopy=hm, cut_robustness=cr, controls=ctrl, P1=all(ctrl.values()), labels=labels, significant=False, runtime_s=time.time() - t0)
    json.dump(res, open(os.path.join(HERE, "results160.json"), "w"), indent=1, default=str)
    L = ["doc 160 results (originator: Shawn Dykes)"]
    for k, p in parts.items():
        L.append(f"{k}: samples {p['n_samples']}, with matter-vev SUSY point {p['samples_with_sol']} ({p['fraction_with_matter_vev']:.2f}), solutions {p['n_sol']}, y/L=1/2: {p['pos_half']}, y/L=0: {p['pos_zero']}, other: {p['pos_other']} {p['other']}; codims {[ (c['position'], c['jac_free_codim']['codim']) for c in p['codims']]}")
    L.append(f"C1 global fixed T: {c1}")
    L.append(f"Q3 global dynamic T: samples {q3['samples']}, with matter vev {q3['samples_with_matter_vev']}, all y/L=1/2 {q3['all_positions_half']}, direct vs reduced root agree {q3['all_agree']}; first rows {q3['rows'][:3]}")
    L.append(f"symmetric loci: {sym}")
    L.append(f"theta route (complex c, pin y/L=1/2): {route}")
    for v, q in pf.items(): L.append(f"pinned y/L=1/2 family {v}: {q['n_pinned_points']} points; codims {[p['codim']['codim'] for p in q['points']]}; Y~0 route {[p['theta_zero_route'] for p in q['points']]}; |W| {[round(p['absW'],4) for p in q['points']]}; ND=-kN0 residual {[round(p['relation_ND_eq_minus_kN0_residual'],3) for p in q['points']]}")
    L.append(f"homotopy: {hm}")
    L.append(f"cut robustness: {cr}")
    L.append(f"planted C2 {pl}; Kahler lemma {lem}")
    L.append(f"controls {ctrl}; labels {labels}")
    open(os.path.join(HERE, "log160.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    if sys.argv[1] == "part": print(run_variant(sys.argv[2]))
    else: main_all()
