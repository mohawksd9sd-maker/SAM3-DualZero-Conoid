"""Doc 143 production run at one resolution: BS control (two integrators), must-fail controls, shooting for a1 = +-1,
delta0 in {0.02, 0.04}, two integrators, independent torsion checks. Originator: Shawn Dykes. Criteria: 85f3bc5."""
import sys, os, json, math, time, pickle
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run143 as R, flow143 as FL, basis143 as BB
SCR = R.SCR


def traj_summary(diags, end):
    last = diags[-1]
    return dict(end=end, t_end=math.exp(end["tau_end"]), last=last,
                trend=[{k: d[k] for k in ("t", "dist_cone", "speed", "lam_max", "cond_max", "metric_eig_min", "metric_eig_max",
                                          "circle_scaled_min", "circle_scaled_max", "compat_wedge", "norm_ratio_min", "norm_ratio_max", "da_rel", "ds_rel")} for d in diags])


def must_fail(f2, Xs):
    out = {}
    # (a) random non-closed perturbation of a (size 1e-3): unscaled closure residual |d alpha| / |alpha(t0)| must stay > 1e-4
    rng = np.random.default_rng(7)
    tau0 = math.log(0.3); X0, _, _ = R.bs_state(f2, 0.3)
    pert = np.zeros(f2.n); pa = rng.normal(size=f2.n3); pert[:f2.n3] = 1e-3 * pa / np.linalg.norm(pa) * np.linalg.norm(X0[:f2.n3])
    sol = solve_ivp(f2.F, (tau0, math.log(10)), X0 + pert, method="DOP853", rtol=1e-10, atol=1e-12, t_eval=np.linspace(tau0, math.log(10), 8))
    a0n = np.linalg.norm(X0[:f2.n3]) * 0.3 ** 3
    res = [float(np.linalg.norm(f2.B.D[3] @ sol.y[:f2.n3, k]) * math.exp(3 * sol.t[k]) / a0n) for k in range(len(sol.t))]
    out["a_nonclosed_unscaled_closure_residual"] = dict(values=res, detected=bool(min(res) > 1e-4),
                                                         scaled_values=[float(np.linalg.norm(f2.B.D[3] @ sol.y[:f2.n3, k]) / np.linalg.norm(sol.y[:f2.n3, k])) for k in range(len(sol.t))])
    # (b) wrong flow sign must fail the BS comparison
    fw = FL.Flow2(f2.B, sign=-1.0)
    try:
        r = R.bs_control(fw, "DOP853", 1e-11)
    except Exception as e:
        r = dict(error=str(e), max_rel_err=float("inf"))
    out["wrong_sign_BS"] = dict(r, detected=bool(not (r.get("max_rel_err", 0) < 1e-2)))
    return out


def main(C, Ns, tau_max=math.log(50), do_radau=True):
    t0 = time.time()
    b = R.get_basis(C, Ns); f2 = FL.Flow2(b)
    Xs, rec, M, sp = pickle.load(open(os.path.join(SCR, f"series2_C{C}_N{Ns}.pkl"), "rb"))
    res = dict(originator="Shawn Dykes", C=C, Ns=Ns, irreps=[str(W["label"]) for W in b.irreps], basis_sizes={k: b.deg[k]["n"] for k in b.deg},
               spectrum=sp, series=rec, hat_calibration=FL.CAL)
    res["BS"] = [R.bs_control(f2, "DOP853", 1e-11), R.bs_control(f2, "Radau", 1e-10)]
    print("BS", res["BS"], flush=True)
    res["c3_BS"] = R.c3_check(f2, R.bs_state(f2, 1.0)[0], 0.0)
    res["must_fail"] = must_fail(f2, Xs); print("must_fail", json.dumps(res["must_fail"])[:400], flush=True)
    runs = {}
    plan = [(a1, d0, "DOP853", 1e-10) for a1 in (1, -1) for d0 in (0.02, 0.04)]
    if do_radau: plan += [(a1, 0.02, "Radau", 1e-9) for a1 in (1, -1)]
    for a1, d0, meth, rt in plan:
        f2 = FL.Flow2(b)
        sol, diags, end = R.shoot(f2, Xs, a1, d0, meth, rt, tau_max, ndiag=50)
        key = f"a1={a1:+d},delta0={d0},{meth}"
        rr = traj_summary(diags, end)
        # independent torsion check at 3 radii
        taus = [sol.t[0], sol.t[len(sol.t) // 2], sol.t[-1]]
        rr["c3"] = {f"{math.exp(tt):.4g}": R.c3_check(f2, sol.sol(tt), tt) for tt in taus}
        # store dense states at common delta for convergence comparisons
        grid = np.linspace(math.log(0.05), sol.t[-1], 25)
        rr["states_common"] = dict(tau=grid.tolist(), Y=[sol.sol(g).tolist() for g in grid])
        runs[key] = rr
        print(key, json.dumps(end), "c3", rr["c3"], flush=True)
    res["runs"] = runs; res["secs"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(SCR, f"prod_C{C}_N{Ns}.json"), "w"), default=str)
    return res


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), do_radau=(len(sys.argv) < 4 or sys.argv[3] != "noradau"))
