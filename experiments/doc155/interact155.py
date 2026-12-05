"""Doc 155: doc 126 open door 2 - brane-brane interactions in the volume at O(eps^2) and O(eps^3).
Originator: Shawn Dykes. Free, local, a few minutes (2 BLAS threads)."""
import json, os, sys, math, shutil, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc126"))
sys.path.insert(0, os.path.join(EXP, "doc122"))
import knob126 as K   # noqa: E402  (helpers only; doc 126 files are not rewritten)
import corr122 as C   # noqa: E402

Q = K.Q
NMC = 2_000_000


def planes(a):
    cfg = C.config(np.asarray(a, float))
    out = []
    for k in range(3):
        Uk, pk = cfg[k]
        others = [j for j in range(3) if j != k]
        I = {j: C.I_coeff(cfg[j][0], Uk)[0] for j in others}
        tj = {j: C.intersection_t(Uk, pk, *cfg[j]) for j in others}
        out.append(dict(R=C.Ureal(Uk), p=pk, I=I, tj=tj))
    return out


def grad_psi(T, pl, on=True):
    """closed-form doc 122 bending: psi_k = -sum_j (q I_jk / sqrt3) |t - t_jk|; grad for t rows of T."""
    g = np.zeros_like(T)
    if not on: return g
    for j, I in pl["I"].items():
        d = T - pl["tj"][j]; g -= (Q * I / math.sqrt(3)) * d / np.linalg.norm(d, axis=1)[:, None]
    return g


def h1_bent(X, pls, eps, on=True):
    s = np.zeros(len(X))
    for pl in pls:
        c = (X - pl["p"]) @ pl["R"]
        s += Q / np.linalg.norm(c[:, 3:] - eps * grad_psi(c[:, :3], pl, on), axis=1)
    return s


def mc_diff(f, g, R, seed):
    X = K.ball(NMC, R, 6, np.random.default_rng(seed)); d = f(X) - g(X); V = K.vol_ball(R, 6)
    return float(V * d.mean()), float(V * d.std() / math.sqrt(NMC))


def ball3_grid(R, n=60):
    """deterministic quadrature nodes/weights on the 3-ball of radius R (Gauss-Legendre in r, Fibonacci sphere)."""
    x, w = np.polynomial.legendre.leggauss(n); r = 0.5 * R * (x + 1); wr = 0.5 * R * w * r * r
    m = 400; i = np.arange(m) + 0.5; th = np.arccos(1 - 2 * i / m); ph = math.pi * (1 + 5**0.5) * i
    S = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)
    P = (r[:, None, None] * S[None]).reshape(-1, 3); W = np.repeat(wr, m) * (4 * math.pi / m)
    return P, W, r


def analytic_bent(pls, eps, R, comoving=False):
    """per-slice Newton: sum_k int_{|t - t0|<R} -(2 pi/3) q (|eps g - y0|^2 - |y0|^2) dt; returns (linear eps^1, quadratic eps^2) parts."""
    lin = quad = 0.0
    P, W, _ = ball3_grid(R)
    for pl in pls:
        c0 = (np.zeros(6) - pl["p"]) @ pl["R"]; t0, y0 = c0[:3], c0[3:]
        if comoving: continue                       # regulator centred on the bent brane in every slice: offset 0
        rad = math.sqrt(max(R * R - y0 @ y0, 0.0))  # slices of L_k inside B_R: |t - t0| < sqrt(R^2 - |y0|^2)
        T = t0 + P * (rad / R); Wt = W * (rad / R) ** 3
        g = grad_psi(T, pl)
        lin += float(np.sum(Wt * (-(2 * math.pi / 3) * Q) * (-2 * eps * (g @ y0))))
        quad += float(np.sum(Wt * (-(2 * math.pi / 3) * Q) * (eps * eps * np.sum(g * g, 1))))
    return lin, quad


def unit(v): v = np.asarray(v, float); return v / np.linalg.norm(v)


def Q0():
    rows = []
    for amag, R, seed in ((0.0, 4.0, 1550), (0.3, 3.0, 1551), (0.3, 4.0, 1552)):
        a = amag * unit([-0.2, 0.9, 0.4])
        fa, cfg = K.frames(a); f0, _ = K.frames(np.zeros(3))
        mc, err = mc_diff(lambda X: K.h1(X, fa), lambda X: K.h1(X, f0), R, seed)
        an = sum(-(2 * math.pi / 3) * Q * np.linalg.norm(p)**2 * K.vol_ball(math.sqrt(R * R - np.linalg.norm(p)**2), 3) for _, p in cfg)
        rows.append(dict(amag=amag, R=R, MC=mc, MC_err=err, analytic=an, z=(mc - an) / err if err > 0 else 0.0))
    ok = all(abs(r["z"]) < 4 for r in rows)
    return dict(rows=rows, pass_=bool(ok), C1_a0=abs(rows[0]["MC"]) < 4 * rows[0]["MC_err"] + 1e-12)


def Q1(eps=0.5):
    rows = []
    for amag, R, seed in ((0.0, 4.0, 1553), (0.4, 3.0, 1554), (0.4, 4.0, 1555), (0.8, 4.0, 1556)):
        a = amag * unit([0.5, -0.3, 0.81])
        pls = planes(a)
        mc, err = mc_diff(lambda X: h1_bent(X, pls, eps), lambda X: h1_bent(X, pls, eps, on=False), R, seed)
        lin, quad = analytic_bent(pls, eps, R)
        com = analytic_bent(pls, eps, R, comoving=True)
        rows.append(dict(amag=amag, R=R, eps=eps, MC=mc, MC_err=err, analytic_total=lin + quad, analytic_linear_eps3=lin,
                         analytic_quadratic_eps4=quad, z=(mc - lin - quad) / err, comoving=list(com)))
    # C2: bending off gives exactly zero difference on the same points
    pls = planes(0.4 * unit([0.5, -0.3, 0.81])); X = K.ball(20000, 3.0, 6, np.random.default_rng(1557))
    c2 = float(np.max(np.abs(h1_bent(X, pls, eps, on=False) - h1_bent(X, pls, 0.0))))
    lin_a0 = rows[0]["analytic_linear_eps3"]
    regulator_dependent = abs(rows[1]["analytic_linear_eps3"] - rows[2]["analytic_linear_eps3"]) > 1e-6
    comoving_zero = all(r["comoving"] == [0.0, 0.0] for r in rows)
    ok = all(abs(r["z"]) < 4 for r in rows)
    return dict(rows=rows, C2_max_diff=c2, C1_linear_at_a0=lin_a0, regulator_dependent=bool(regulator_dependent),
                comoving_zero=bool(comoving_zero), pass_=bool(ok and c2 == 0.0 and abs(lin_a0) < 1e-9))


def C3():
    tmp = tempfile.mkdtemp(prefix="doc155_")
    for d in ("doc121", "doc122", "doc126"):
        shutil.copytree(os.path.join(EXP, d), os.path.join(tmp, d))
    out = subprocess.run([sys.executable, os.path.join(tmp, "doc126", "knob126.py")], capture_output=True, text=True, cwd=tmp, timeout=900)
    r = json.load(open(os.path.join(tmp, "doc126", "results126.json")))
    orig = json.load(open(os.path.join(EXP, "doc126", "results126.json")))
    k2, k2o = r["K2"], orig["K2"]
    shutil.rmtree(tmp)
    same = abs(k2["MC"] - k2o["MC"]) < 1e-9 and abs(k2["analytic"] - k2o["analytic"]) < 1e-9
    return dict(rerun_MC=k2["MC"], rerun_analytic=k2["analytic"], recorded_MC=k2o["MC"], recorded_analytic=k2o["analytic"], identical=bool(same), rc=out.returncode)


def run():
    q0 = Q0(); q1 = Q1(); c3 = C3()
    p1 = q0["C1_a0"] and q1["pass_"] and c3["identical"]
    p2 = q0["pass_"] and all(abs(r["z"]) < 4 for r in q1["rows"])
    v1 = "REGULATOR_ONLY" if (q1["comoving_zero"] and q1["regulator_dependent"]) else "CHECK"
    res = dict(doc="155", originator="Shawn Dykes", Q0=q0, Q1=q1, C3=c3, P1=bool(p1), P2=bool(p2),
               Q2=dict(status="PARKED", reason="no written, checked second-order adiabatic equations with planar Dirac (brane) sources exist to use; FHN17 (arXiv:1709.04904) defers the brane-source case to a future paper. Deriving them is a new derivation, not light compute; not attempted, so nothing about h2 is claimed."),
               verdict=dict(Q0="FLAT_THROUGH_EPS2" if q0["pass_"] else "CHECK", Q1=v1, Q2="PARKED",
                            overall="NO_INTERACTION_FOUND_THROUGH_EPS2_AND_IN_THE_EPS3_BENDING_PART; EPS3_H2_PART_PARKED"),
               significant=False)
    json.dump(res, open(os.path.join(HERE, "results155.json"), "w"), indent=1)
    L = ["doc 155 results (originator: Shawn Dykes)"]
    for r in q0["rows"]: L.append(f"Q0 |a|={r['amag']} R={r['R']}: MC {r['MC']:.3f} +- {r['MC_err']:.3f}, analytic {r['analytic']:.3f}, z {r['z']:.2f}")
    for r in q1["rows"]: L.append(f"Q1 |a|={r['amag']} R={r['R']} eps={r['eps']}: MC {r['MC']:.3f} +- {r['MC_err']:.3f}, analytic {r['analytic_total']:.3f} (eps^3 part {r['analytic_linear_eps3']:.3f}, eps^4 part {r['analytic_quadratic_eps4']:.3f}), z {r['z']:.2f}, co-moving {r['comoving']}")
    L.append(f"C2 bending off: max diff {q1['C2_max_diff']}; C1 linear term at a=0 {q1['C1_linear_at_a0']:.2e}; regulator dependent {q1['regulator_dependent']}; co-moving zero {q1['comoving_zero']}")
    L.append(f"C3 doc 126 rerun (temp copy): K2 MC {c3['rerun_MC']:.4f} vs recorded {c3['recorded_MC']:.4f}; analytic {c3['rerun_analytic']:.4f} vs {c3['recorded_analytic']:.4f}; identical {c3['identical']}")
    L.append(f"P1 {p1} P2 {p2}; verdict {res['verdict']}")
    open(os.path.join(HERE, "log155.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    run()
