"""Doc 134 - Dorey's additive constant C(tau) in the compact T7/S3 model and the W = 0 vacuum.
Originator: Shawn Dykes. Criteria: experiments/doc134/criteria134.json (pre-registered). Free, local."""
import json, os, sys, math
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc132"))
import strong132 as s132

mp.mp.dps = 30
rng = np.random.default_rng(134)
KEYS = ("w1", "w1+w2", "w2")          # Higgs, dyonic-confining, monopole-confining (Dorey sec. 3)


def ek(tau):
    """e_k(tau) with 2w1 = 2 pi i, 2w2 = 2 pi i tau, via theta constants."""
    q = mp.exp(1j * mp.pi * tau)
    t2, t3, t4 = (mp.jtheta(n, 0, q) ** 4 for n in (2, 3, 4))
    c = (mp.pi / (2 * mp.pi * 1j)) ** 2          # (pi / 2 w1)^2 = -1/4
    return {"w1": c * (t3 + t4) / 3, "w1+w2": c * (t2 - t4) / 3, "w2": -c * (t2 + t3) / 3}


def ek_direct(tau):
    w1, w2 = mp.pi * 1j, mp.pi * 1j * tau
    P, _ = s132.weierstrass(w1, w2)
    return {"w1": P(w1), "w1+w2": P(w1 + w2), "w2": P(w2)}


def Eis(k, tau, N=200):
    q = mp.exp(2j * mp.pi * tau)
    coef = {2: -24, 4: 240, 6: -504}[k]
    return 1 + coef * mp.fsum(mp.mpf(sum(d ** (k - 1) for d in range(1, n + 1) if n % d == 0)) * q ** n for n in range(1, N))


def jinv(tau):
    E4, E6 = Eis(4, tau), Eis(6, tau)
    return 1728 * E4 ** 3 / (E4 ** 3 - E6 ** 2)


def dim_Mk(k):
    if k % 2 or k < 0: return 0
    return k // 12 + (0 if k % 12 == 2 else 1)


def C1():
    taus = [mp.mpc(0.13, 1.21), mp.mpc(-0.4, 0.95), mp.mpc(0.31, 1.6)]
    # theta forms vs direct Weierstrass (internal two-way)
    td = max(abs(ek(t)[k] - ek_direct(t)[k]) for t in taus[:2] for k in KEYS)
    # (a) no weight-2 modular form; E2 anomalous, E4 E6 modular
    anomaly = [abs(Eis(2, -1 / t) - t ** 2 * Eis(2, t) - 6 * t / (mp.pi * 1j)) for t in taus]
    E2_nonmod = [abs(Eis(2, -1 / t) - t ** 2 * Eis(2, t)) for t in taus]
    E4mod = [abs(Eis(4, -1 / t) - t ** 4 * Eis(4, t)) for t in taus]
    way_a = dim_Mk(2) == 0 and dim_Mk(4) == 1 and dim_Mk(12) == 2 and max(anomaly) < 1e-15 and min(E2_nonmod) > 0.1 and max(E4mod) < 1e-15
    # (b) e_k permuted with weight 2 under S and T, sum zero
    errS, errT, sums = [], [], []
    for t in taus:
        e, eS, eT = ek(t), ek(-1 / t), ek(t + 1)
        a = sorted([complex(v) for v in e.values()], key=lambda z: (round(z.real, 8), round(z.imag, 8)))
        bS = sorted([complex(v / t ** 2) for v in eS.values()], key=lambda z: (round(z.real, 8), round(z.imag, 8)))
        bT = sorted([complex(v) for v in eT.values()], key=lambda z: (round(z.real, 8), round(z.imag, 8)))
        errS.append(max(abs(x - y) for x, y in zip(a, bS))); errT.append(max(abs(x - y) for x, y in zip(a, bT)))
        sums.append(abs(sum(e.values())))
    way_b = max(errS) < 1e-12 and max(errT) < 1e-12 and max(sums) < 1e-20
    return dict(theta_vs_direct=float(td), dim_M2=dim_Mk(2), E2_anomaly_residual=float(max(anomaly)), E2_nonmodular_min=float(min(E2_nonmod)),
                E4_modular_err=float(max(E4mod)), S_perm_err=float(max(errS)), T_perm_err=float(max(errT)), sum_e_max=float(max(sums)),
                way_a=bool(way_a), way_b=bool(way_b), C_fixed=0 if (way_a and way_b and td < 1e-6) else None, pass_=bool(way_a and way_b and td < 1e-6))


def C2():
    roots = []
    for k in KEYS:
        for x in np.linspace(-1.4, 1.4, 8):
            for y in (0.45, 0.8, 1.3, 2.2):
                try:
                    r = mp.findroot(lambda t: ek(t)[k], mp.mpc(x, y))
                except Exception:
                    continue
                if mp.im(r) <= 0.2 or abs(mp.re(r)) > 1.6 or abs(ek(r)[k]) > 1e-20: continue
                if any(abs(r - rr[1]) < 1e-8 and k == rr[0] for rr in roots): continue
                roots.append((k, r))
    rows = []
    for k, r in roots:
        d = mp.diff(lambda t: ek(t)[k], r)
        rows.append(dict(k=k, tau=[float(mp.re(r)), float(mp.im(r))], j=float(abs(jinv(r))), E6=float(abs(Eis(6, r))), deriv=float(abs(d))))
    at_i = [rw for rw in rows if abs(rw["tau"][0]) < 1e-8 and abs(rw["tau"][1] - 1) < 1e-8]
    ok = len(rows) > 0 and all(abs(rw["j"] - 1728) < 1e-6 and rw["E6"] < 1e-10 and rw["deriv"] > 1e-3 for rw in rows) and len(at_i) == 1 and at_i[0]["k"] == "w1+w2"
    return dict(n_roots=len(rows), roots=rows, root_at_i=at_i, pass_=bool(ok))


def eta(tau, N=200):
    q = mp.exp(2j * mp.pi * tau)
    return mp.exp(2j * mp.pi * tau / 24) * mp.fprod(1 - q ** n for n in range(1, N))


def make_W(k, hname, A, bulk=None):
    def W(T):
        T0, T1, T2, T3 = T
        h = 1 if hname == "1" else eta(T0) ** (-12)
        w = A * h * ek(T0)[k] / (T1 * T2 * T3)
        if bulk is not None:
            c, N0, Na = bulk
            w += c + N0 * T0 + Na[0] * T1 + Na[1] * T2 + Na[2] * T3
        return w
    return W


WEIGHTS = (4, 1, 1, 1)


def Fterms(W, x):
    T = [mp.mpc(x[i], x[4 + i]) for i in range(4)]
    w = W(T); out = []
    for i in range(4):
        def f(z, i=i):
            TT = list(T); TT[i] = z; return W(TT)
        d = mp.diff(f, T[i])
        D = d - WEIGHTS[i] * w / (T[i] - mp.conj(T[i]))
        out += [float(mp.re(D)), float(mp.im(D))]
    return np.array(out), complex(w)


def search(W, n=12, imin=0.3):
    hits = []
    for _ in range(n):
        x0 = np.concatenate([rng.normal(scale=0.5, size=4), 0.6 + 2.5 * rng.random(4)])
        try:
            r = least_squares(lambda x: Fterms(W, x)[0], x0, bounds=([-3] * 4 + [imin] * 4, [3] * 4 + [30] * 4), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=300)
        except Exception:
            continue
        F, w = Fterms(W, r.x)
        if np.max(np.abs(F)) < 1e-9 and np.max(r.x[4:]) < 29.9:
            hits.append(dict(x=r.x.tolist(), W=[w.real, w.imag], maxF=float(np.max(np.abs(F)))))
    return hits


def C3():
    # analytic: at tau = i, W_{w1+w2} = 0 but dW/dT0 = A h e'(i)/(T1T2T3) != 0
    d_at_i = abs(mp.diff(lambda t: ek(t)["w1+w2"], mp.mpc(0, 1)))
    T = [mp.mpc(0, 1), mp.mpc(0.2, 2), mp.mpc(-0.1, 1.5), mp.mpc(0.3, 3)]
    out = {}
    total = 0
    for k in KEYS:
        for hname in ("1", "eta^-12"):
            W = make_W(k, hname, 1.0)
            F, w = Fterms(W, np.array([float(mp.re(t)) for t in T] + [float(mp.im(t)) for t in T]))
            hits = search(W, n=6)
            out[f"{k}|h={hname}"] = dict(n_susy=len(hits), F_at_tau_i=float(np.max(np.abs(F))) if k == "w1+w2" else None)
            total += len(hits)
    ok = total == 0 and d_at_i > 1e-3 and out["w1+w2|h=1"]["F_at_tau_i"] > 1e-3
    return dict(de_dtau_at_i=float(d_at_i), searches=out, total_susy_points=total, pass_=bool(ok))


def C4():
    # exploratory: bulk fluxes added; re-verify hits with a second, independent finite-difference evaluation
    res = []
    for trial in range(4):
        c = float(rng.choice([-3, -2, -1, 1, 2, 3])); N0 = float(rng.choice([-2, -1, 1, 2])); Na = [float(rng.choice([-2, -1, 1, 2])) for _ in range(3)]
        k = KEYS[trial % 3]
        W = make_W(k, "1", 1.0, bulk=(c, N0, Na))
        hits = search(W, n=8, imin=1.0)
        ver = []
        for h_ in hits:
            x = np.array(h_["x"]); eps = 1e-6
            T = [complex(x[i], x[4 + i]) for i in range(4)]
            w = complex(W([mp.mpc(t) for t in T]))
            D = []
            for i in range(4):
                Tp = list(T); Tm = list(T); Tp[i] += eps; Tm[i] -= eps
                d = (complex(W([mp.mpc(t) for t in Tp])) - complex(W([mp.mpc(t) for t in Tm]))) / (2 * eps)
                D.append(abs(d - WEIGHTS[i] * w / (T[i] - np.conj(T[i]))))
            ver.append(dict(W=[w.real, w.imag], max_D_fd=float(max(D)), ImT=[float(v) for v in x[4:]]))
        res.append(dict(k=k, c=c, N0=N0, Na=Na, n_hits=len(hits), verified=ver))
    return dict(trials=res, note="exploratory; W != 0 hits would be AdS, not the W = 0 question", pass_=True)


def C5():
    t = mp.mpc(0, 1)
    e = ek(t)
    x_dyonic = complex(mp.exp(mp.pi * 1j * (1 + t)))
    th = mp.mpc(0.5, 0.5); eh = ek(th)["w1"]
    dh = mp.diff(lambda z: ek(z)["w1"], th)
    return dict(higgs_W_zero_at_tau=[0.5, 0.5], higgs_e_at_that_tau=float(abs(eh)), higgs_de_dtau_there=float(abs(dh)),
                higgs_note="the Higgs vacuum (x = -1 on Dorey's torus) has W = 0 at tau = (+-1 + i)/2 (g^2 = 8 pi, strong coupling), but dW/dT0 != 0 there, so not SUSY",
                W_zero_vacuum_at_tau_i="w1+w2 (S-fixed dyonic point)", x_of_that_point=[x_dyonic.real, x_dyonic.imag],
                e_at_tau_i={k: [float(mp.re(v)), float(mp.im(v))] for k, v in e.items()}, pass_=bool(abs(e["w1+w2"]) < 1e-20 and abs(e["w1"]) > 1e-3 and abs(eh) < 1e-20 and abs(dh) > 1e-3))


def main():
    res = dict(C1=C1(), C2=C2(), C3=C3(), C4=C4(), C5=C5())
    core = all(res[k]["pass_"] for k in ("C1", "C2", "C3", "C5"))
    res["outcome"] = "W0_VACUUM_EXCLUDED_IN_FRAMEWORK" if core else "UNDETERMINED"
    res["originator"] = "Shawn Dykes"
    json.dump(res, open(os.path.join(HERE, "results134.json"), "w"), indent=1, default=str)
    lines = [f"{k}: pass={res[k]['pass_']} {json.dumps({kk: vv for kk, vv in res[k].items() if kk != 'pass_'}, default=str)}" for k in ("C1", "C2", "C3", "C4", "C5")]
    lines.append(f"outcome {res['outcome']}")
    open(os.path.join(HERE, "log134.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
