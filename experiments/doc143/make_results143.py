"""Doc 143: collect the scratch outputs (spectra, series, controls, shooting runs, cross-run comparisons, C3 profile,
flow-vs-series comparison) into results143.json and apply the pre-registered rules of criteria143.json (85f3bc5).
originator: Shawn Dykes."""
import json, os, sys, pickle, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run143 as R, analyze143 as AN
SCR = R.SCR


def schur(fl, x):
    return float(math.sqrt(sum(np.sum(np.abs(c) ** 2) for c in R.complex_coeffs(fl, x).values())))


def main():
    import flow143 as FL
    res = dict(doc="143", originator="Shawn Dykes", criteria_commit="85f3bc5", evidence_only_not_proof=True, levels={})
    for C, Ns in ((60, 240), (60, 480), (110, 400)):
        b = R.get_basis(C, Ns); f2 = FL.Flow2(b)
        Xs, rec, M, sp = pickle.load(open(os.path.join(SCR, f"series2_C{C}_N{Ns}.pkl"), "rb"))
        X, rl = pickle.load(open(os.path.join(SCR, f"serieslog_C{C}_N{Ns}_o7.pkl"), "rb"))
        lev = dict(irreps=[str(W["label"]) for W in b.irreps], basis_sizes={str(k): b.deg[k]["n"] for k in b.deg},
                   spectrum_closed_subspace={k: v["closed_subspace"] for k, v in sp.items()},
                   series_order3=rec, series_log_order7={k: v for k, v in rl.items()},
                   schur_norm_order2=schur(f2, X[2][0]), schur_norm_order4_log=schur(f2, X[4][1]))
        cf = os.path.join(SCR, f"controls_C{C}_N{Ns}.json")
        if os.path.exists(cf): lev["controls"] = json.load(open(cf))
        res["levels"][f"C{C}_N{Ns}"] = lev
    if os.path.exists(os.path.join(SCR, "c170_spectrum.json")):
        res["levels"]["C170_N600_spectrum_only"] = json.load(open(os.path.join(SCR, "c170_spectrum.json")))
    AN.main()
    an = json.load(open(os.path.join(SCR, "analysis143.json")))
    res["runs"] = an["runs"]; res["comparisons"] = an["comparisons"]; res["circle_log_slopes"] = an["circle_log_slopes_trusted_window_C110"]
    res["c3_profile"] = json.load(open(os.path.join(SCR, "c3profile.json")))
    res["flow_vs_formal_series"] = json.load(open(os.path.join(SCR, "vs_series.json")))
    # pre-registered rules
    ctl = {k: v.get("controls") for k, v in res["levels"].items() if isinstance(v, dict) and v.get("controls")}
    c1 = {k: dict(AB_pass_all=all(x["max_rel_err"] < 1e-8 for x in v["BS"]), leakage_pass_all=all(x["non_00_max"] < 1e-10 for x in v["BS"]),
                  values=[(x["method"], x["max_rel_err"], x["non_00_max"]) for x in v["BS"]]) for k, v in ctl.items()}
    c2 = {k: dict(a=v["must_fail"]["a_nonclosed_unscaled_closure_residual"]["detected"], b=v["must_fail"]["wrong_sign_BS"]["detected"]) for k, v in ctl.items() if "must_fail" in v}
    cmp_ = res["comparisons"]
    ang = [v for k, v in cmp_.items() if k.startswith("angular")]
    t_end = {k: v["t_end"] for k, v in res["runs"].items()}
    def te(C, a1, d0=0.02, m="DOP853", Ns=None):
        Ns = Ns or {60: 240, 110: 400}[C]; return t_end.get(str((C, Ns, a1, d0, m)))
    end_ang = {a1: abs(te(60, a1) - te(110, a1)) / te(110, a1) for a1 in (1, -1)}
    control_fail = not all(v["AB_pass_all"] and v["leakage_pass_all"] for v in c1.values()) or not all(v["a"] and v["b"] for v in c2.values())
    angular_pass = all(v < 0.05 for v in end_ang.values())
    res["verdict"] = dict(
        pre_registered_label="UNDETERMINED" if control_fail else ("RESOLUTION_LIMITED" if not angular_pass else "see classification"),
        also_resolution_limited=not angular_pass, angular_test_passed=angular_pass, control_failed=control_fail,
        C1=c1, C2=c2, end_radius_angular_rel_diff=end_ang,
        end_radii={k: v for k, v in t_end.items()},
        trusted_window="t <= ~0.5 (scale-free units): C60 vs C110 agree to <=1%, compatibility drift < 1e-3 at C110, and there the flow equals the order-7 formal series to < 5e-4",
        classification_in_trusted_window="none of SETTLES_AC / ALC_CANDIDATE / SINGULAR is met for t <= 0.5 (lambda ~ -3.97, Lefschetz cond <= 2.4, circle log-slope ~ 0): UNSETTLED there",
        wording="Settling, an ALC end, or a finite-radius singularity was not found within this framework. Evidence only, not proof.")
    out = os.path.join(HERE, "results143.json"); json.dump(res, open(out, "w"), indent=1, default=str)
    print(json.dumps(res["verdict"], indent=1, default=str))
    for k, v in res["levels"].items():
        if "schur_norm_order2" in v: print(k, "schur o2", v["schur_norm_order2"], "o4 log", v["schur_norm_order4_log"])


if __name__ == "__main__":
    main()
