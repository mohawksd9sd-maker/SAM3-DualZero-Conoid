"""Doc 142, part C: the Sp(2)-invariant cohomogeneity-one G2 ODE on R+ x CP3 in the repo's normalisation,
derived from the repo's nearly-Kahler forms, checked against the literature (Bryant-Salamon / CGLP), reproduced
numerically two ways, verified torsion-free directly with the repo's Hitchin map, plus a must-fail control and
the map of the whole Sp(2) sector. Originator: Shawn Dykes. Free, local. Criteria: criteria142.json (444ab3f)."""
import sys, os, json, math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
for p in ("doc137b", "doc137c"): sys.path.insert(0, os.path.join(HERE, "..", p))
import nk_cp3 as nk
import g2alg as A7
G, E = nk.G, nk.E
J, OM, REO, IMO = nk.nk_structure(1)


def mat2(w):
    W = np.zeros((6, 6))
    for (a, b), i in E.idx[2].items(): W[a, b] = w[i]; W[b, a] = -w[i]
    return W


def vec2(W): return np.array([W[a, b] for (a, b) in E.basis[2]])


def coef(target, basis):
    M = np.array(basis).T
    c, *_ = np.linalg.lstsq(M, target, rcond=None)
    return c, float(np.linalg.norm(M @ c - target) / max(np.linalg.norm(target), 1e-300))


def split_forms():
    ad = G.adh
    comm = [ad[i] @ ad[j] - ad[j] @ ad[i] for i in range(4) for j in range(i + 1, 4)]
    u, s, vt = np.linalg.svd(np.array([c.ravel() for c in comm]))
    k = int((s > 1e-9 * s.max()).sum())
    sp1 = [vt[i].reshape(6, 6) for i in range(k)]
    u2, s2, vt2 = np.linalg.svd(np.vstack(sp1))
    r = int((s2 > 1e-9 * s2.max()).sum())
    F = vt2[r:].T                     # 6 x 2 fibre basis (orthonormal)
    PF = F @ F.T; PB = np.eye(6) - PF
    W = mat2(OM)
    wF, wB = vec2(PF @ W @ PF), vec2(PB @ W @ PB)
    return dict(sp1_dim=k, fibre_dim=F.shape[1], mixed=float(np.abs(W - PF @ W @ PF - PB @ W @ PB).max()), PF=PF, PB=PB), wF, wB


INFO, WF, WB = split_forms()
W4 = lambda a, b: E.wedge_form(a, 2, 2) @ b


def derive():
    d = G.d0
    out = dict(split=dict((k, v) for k, v in INFO.items() if k in ("sp1_dim", "fibre_dim", "mixed")))
    out["d_ReOmega"] = float(np.abs(d[3] @ REO).max())
    (x,), rx = coef(d[2] @ WF, [REO]); (y,), ry = coef(d[2] @ WB, [REO])
    (p, q), rpq = coef(d[3] @ IMO, [W4(WF, WB), W4(WB, WB)])
    out.update(x=x, y=y, fit_res=[rx, ry, rpq], p=p, q=q)
    out["link_closure_omega2"] = float(max(np.abs(d[4] @ W4(WF, WB)).max(), np.abs(d[4] @ W4(WB, WB)).max()))
    # ReOmega has type F^B^B only (scales as A B^2)
    PF = INFO["PF"]
    def type_count(f, nF):
        tot = 0.0
        for t, i in E.idx[3].items():
            pass
        return tot
    # project ReOmega onto pieces with exactly nF fibre legs using the fibre projector
    T = A7.full(np.concatenate([[0] * 0, REO]), 3) if False else None
    R3 = np.zeros((6, 6, 6))
    for (a, b, c), i in E.idx[3].items():
        for (u, v, w), sg in (((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((b, a, c), -1), ((a, c, b), -1), ((c, b, a), -1)):
            R3[u, v, w] = sg * REO[i]
    PB = INFO["PB"]
    BBB = np.einsum('ia,jb,kc,abc->ijk', PB, PB, PB, R3); FFx = np.einsum('ia,jb,abc->ijc', PF, PF, R3)
    out["ReOmega_BBB_part"] = float(np.abs(BBB).max()); out["ReOmega_FF_part"] = float(np.abs(FFx).max())
    # ODE from closure/coclosure: (AB^2)' = -x A^2 - y B^2 ; B' = q A/(2B) ; A' = p/2 - q A^2/(2B^2); consistency x = -q/2, y = -p/2
    out["consistency"] = [float(x + q / 2), float(y + p / 2)]
    out["literature_BS_ODE_in_repo_normalisation"] = "A' = 2 - A^2/B^2, B' = A/B (CGLP a' = 1 - a^2/b^2, b' = a/b with A = 2a, B = sqrt2 b)"
    out["match_literature"] = bool(abs(p - 4) < 1e-10 and abs(q - 2) < 1e-10)
    return out


def phi7(Aa, Bb):
    """phi = A B^2 ReOmega - dt ^ (A^2 omega_F + B^2 omega_B)  (KL cone convention at A = B = t)"""
    return A7.emb(3, False) @ (Aa * Bb ** 2 * REO) - A7.emb(2, True) @ (Aa ** 2 * WF + Bb ** 2 * WB)


def dform(F_of_t, t, k, h=1e-3):
    Pa, Pb = A7.split(k)
    F0 = F_of_t(t)
    dF = [(F_of_t(t + s * h)) for s in (-2, -1, 1, 2)]
    Ft = (dF[0] - 8 * dF[1] + 8 * dF[2] - dF[3]) / (12 * h)
    beta, alpha = Pa @ F0, Pb @ F0
    out = A7.emb(k, True) @ (Pb @ Ft - G.d0[k - 1] @ beta)
    if k + 1 <= 6: out = out + A7.emb(k + 1, False) @ (G.d0[k] @ alpha)
    return out, float(np.linalg.norm(F0))


def rhs_true(t, y): Aa, Bb = y; return [2 - Aa ** 2 / Bb ** 2, Aa / Bb]
def rhs_wrong(t, y): Aa, Bb = y; return [2 - Aa ** 2 / (2 * Bb ** 2), Aa / Bb]


def t_of_r(r):
    # t(r) = int_1^r dr/sqrt(1 - r^-4); substitute r = 1 + s^2 (removes the endpoint singularity)
    # integrand after r = 1 + u, u = s^2: 2 (1+u)^2 / sqrt(4 + 6u + 4u^2 + u^3)  (no cancellation near the bolt)
    f = lambda s: 2 * (1 + s * s) ** 2 / math.sqrt(4 + 6 * s * s + 4 * s ** 4 + s ** 6)
    return quad(f, 0, math.sqrt(r - 1), epsabs=1e-13, epsrel=1e-13, limit=200)[0]


def bs_state(t):
    r = brentq(lambda r: t_of_r(r) - t, 1.0, 1 + t * t + 2 * t + 5, xtol=1e-15, rtol=1e-15)
    return r * math.sqrt(1 - r ** -4), r, r


def bs_runs():
    t0, t1 = 0.05, 20.0
    A0, B0, _ = bs_state(t0)
    ts = np.linspace(t0, t1, 41)
    exact = np.array([bs_state(t)[:2] for t in ts])
    res = {}
    for meth, rtol in (("DOP853", 1e-12), ("Radau", 1e-11)):
        sol = solve_ivp(rhs_true, (t0, t1), [A0, B0], method=meth, rtol=rtol, atol=1e-14, t_eval=ts, dense_output=True)
        Y = sol.y.T
        relerr = float(np.max(np.abs(Y - exact) / np.abs(exact)))
        inv = Y[:, 1] ** 4 * (1 - Y[:, 0] ** 2 / Y[:, 1] ** 2)
        res[meth] = dict(rtol=rtol, max_rel_err_vs_closed_form=relerr, invariant_C_range=[float(inv.min()), float(inv.max())], sol=sol)
    return res, (t0, A0, B0)


def torsion_along(sol, ts):
    out = []
    for t in ts:
        phi_t = lambda s: phi7(*sol.sol(s))
        dphi, nphi = dform(phi_t, t, 3)
        psi_t = lambda s: A7.Theta(phi_t(s))
        dpsi, npsi = dform(psi_t, t, 4)
        out.append(max(np.linalg.norm(dphi) / nphi, np.linalg.norm(dpsi) / npsi))
    return out


def sector_map():
    """Sp(2) sector: 1 - A^2/B^2 = C B^-4 (first integral). Integrate inward from large B along each C."""
    out = {}
    for C in (2.0, 1.0, 0.25, 0.0, -0.25, -1.0):
        B1 = 6.0; A1 = B1 * math.sqrt(1 - C * B1 ** -4)
        ev_bolt = lambda t, y: y[0] - 1e-6; ev_bolt.terminal = True
        ev_blow = lambda t, y: y[0] / y[1] - 1e4; ev_blow.terminal = True
        ev_B0 = lambda t, y: y[1] - 1e-4; ev_B0.terminal = True
        sol = solve_ivp(rhs_true, (0, -50), [A1, B1], method="DOP853", rtol=1e-12, atol=1e-14, events=[ev_bolt, ev_blow, ev_B0])
        Aend, Bend = sol.y[:, -1]
        kind = ("bolt (A -> 0, B -> C^(1/4)): smooth complete Bryant-Salamon, scale C^(1/4)" if C > 0 else
                "cone (A = B = t, vertex at t = 0)" if C == 0 else "singular: A/B -> infinity as B -> 0 at finite t")
        out[str(C)] = dict(end_A=float(Aend), end_B=float(Bend), B_predicted_bolt=(C ** 0.25 if C > 0 else None),
                           t_extent_inward=float(-sol.t[-1]), status=int(sol.status), kind=kind)
    return out


def main():
    out = {"originator": "Shawn Dykes"}
    der = derive(); out["derivation"] = der; print("derivation", json.dumps(der, default=str), flush=True)
    # ansatz psi check: Theta(phi) vs -A B^2 dt^ImOmega - 1/2 omega_t^2 (up to the overall orientation sign of doc 137c)
    rng = np.random.default_rng(1)
    errs = []
    for _ in range(3):
        a, b = rng.uniform(0.3, 2, 2)
        th = A7.Theta(phi7(a, b)); wt = a * a * WF + b * b * WB
        psi = -A7.emb(3, True) @ (a * b * b * IMO) - A7.emb(4, False) @ (W4(wt, wt) / 2)
        errs.append(min(np.abs(th - psi).max(), np.abs(th + psi).max()) / np.abs(psi).max())
    out["psi_ansatz_check"] = float(max(errs))
    runs, ic = bs_runs()
    out["BS"] = {m: {k: v for k, v in r.items() if k != "sol"} for m, r in runs.items()}
    out["BS"]["initial_condition"] = dict(t0=ic[0], A0=ic[1], B0=ic[2])
    print("BS", json.dumps(out["BS"]), flush=True)
    ts_chk = [0.3, 1.0, 2.5, 6.0]
    tor = {m: torsion_along(runs[m]["sol"], ts_chk) for m in runs}
    out["torsion_direct_BS"] = dict(t=ts_chk, residual=tor)
    wrong = solve_ivp(rhs_wrong, (ic[0], 20), [ic[1], ic[2]], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    out["must_fail_wrong_ODE"] = dict(t=ts_chk, residual=torsion_along(wrong, ts_chk))
    cone = solve_ivp(rhs_true, (0.5, 5), [0.5, 0.5], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    out["cone_control"] = dict(max_dev=float(np.abs(cone.sol(np.linspace(0.5, 5, 20)) - np.linspace(0.5, 5, 20)).max()),
                               torsion=torsion_along(cone, [1.0, 3.0]))
    # linearisation at the cone (rates of the Sp(2) sector, way 2(a))
    Mlin = np.array([[-3.0, 2.0], [1.0, -2.0]])           # t alpha' , t beta' for A = t(1+alpha), B = t(1+beta)
    out["linearised_rates"] = sorted(np.linalg.eigvals(Mlin).real.tolist())
    # numerical linearisation check: Jacobian of t*(rhs - 1) at the cone
    h = 1e-7; Jn = np.zeros((2, 2))
    for j in range(2):
        e = np.zeros(2); e[j] = h
        f = lambda v: (np.array(rhs_true(1.0, [1 + v[0], 1 + v[1]])) - (1 + v)) * 1.0
        Jn[:, j] = (f(e) - f(-e)) / (2 * h)
    out["linearised_rates_numeric"] = sorted(np.linalg.eigvals(Jn).real.tolist())
    out["sector_map"] = sector_map()
    bs_ok = all(r["max_rel_err_vs_closed_form"] < 1e-9 for r in out["BS"].values() if isinstance(r, dict) and "rtol" in r)
    tor_ok = all(max(v) < 1e-6 for v in tor.values())
    fail_ok = min(out["must_fail_wrong_ODE"]["residual"]) > 1e-3
    out["controls_pass"] = dict(BS_exact=bs_ok, torsion_direct=tor_ok, must_fail=bool(fail_ok), derivation_matches_literature=der["match_literature"],
                                rate1_in_sp2_sector=bool(any(abs(r - 1) < 1e-6 for r in out["linearised_rates"])))
    json.dump(out, open(os.path.join(HERE, "results142_ode.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k not in ("derivation",)}, indent=1, default=str))


if __name__ == "__main__":
    main()
