"""Doc 143 analysis: compare shooting runs at common radii (scale-free t) across angular level, integrator, inner radius
and sample count, using basis-independent scalar diagnostics; find the trusted window and classify per criteria143.json.
originator: Shawn Dykes. Criteria: 85f3bc5."""
import json, glob, math, os, sys
import numpy as np
SCR = "/workspace/sam3-143-scratch"
KEYS = ("lam_max", "cond_max", "metric_eig_min", "metric_eig_max", "circle_scaled_min", "circle_scaled_max")


def load_runs():
    runs = {}
    for fn in sorted(glob.glob(os.path.join(SCR, "shots_*.json"))):
        base = os.path.basename(fn)
        C = int(base.split("_C")[1].split("_")[0]); Ns = int(base.split("_N")[1].split("_")[0].split(".")[0])
        for k, v in json.load(open(fn)).items():
            a1 = int(k.split("a1=")[1].split(",")[0]); d0 = float(k.split("d0=")[1].split(",")[0]); meth = k.split(",")[-1]
            runs[(C, Ns, a1, d0, meth)] = v
    return runs


def series(v):
    ds = [d for d in v["diags"] if isinstance(d, dict)]
    t = np.array([d["t"] for d in ds]); return t, {k: np.array([d[k] for d in ds]) for k in KEYS + ("compat_wedge",)}


def interp(v, tq):
    t, s = series(v)
    return {k: np.interp(np.log(tq), np.log(t), s[k], left=np.nan, right=np.nan) for k in s}


def reldiff(A, B, keys=KEYS):
    out = {}
    for k in keys:
        a, b = A[k], B[k]
        out[k] = np.abs(a - b) / np.maximum(np.abs(b), 1e-300)
    return out


def compare(runs, r1, r2, tq):
    if r1 not in runs or r2 not in runs: return None
    A, B = interp(runs[r1], tq), interp(runs[r2], tq)
    rd = reldiff(A, B); worst = np.nanmax(np.array([rd[k] for k in KEYS]), axis=0)
    return worst, A, B


def main():
    runs = load_runs()
    tq = np.exp(np.linspace(math.log(0.05), math.log(3.0), 60))
    res = dict(originator="Shawn Dykes", criteria_commit="85f3bc5", runs={}, comparisons={})
    for key, v in runs.items():
        e = v["end"]; de = e.get("diag_at_end", {})
        t, s = series(v)
        ok = s["compat_wedge"] < 1e-3
        t_compat = float(t[ok][-1]) if ok.any() else float("nan")
        res["runs"][str(key)] = dict(t_end=e["t_end"], message=e["message"], c3=v["c3"],
                                     end_diag={k: de.get(k) for k in KEYS + ("compat_wedge", "norm_ratio_min")} if isinstance(de, dict) else de,
                                     last_t_compat_below_1em3=t_compat)
    pairs = []
    for a1 in (1, -1):
        pairs += [(f"angular a1={a1:+d} d0=0.02", (60, 240, a1, 0.02, "DOP853"), (110, 400, a1, 0.02, "DOP853")),
                  (f"angular a1={a1:+d} d0=0.04", (60, 240, a1, 0.04, "DOP853"), (110, 400, a1, 0.04, "DOP853")),
                  (f"radial C60 a1={a1:+d}", (60, 240, a1, 0.02, "Radau"), (60, 240, a1, 0.02, "DOP853")),
                  (f"radial C110 a1={a1:+d}", (110, 400, a1, 0.02, "Radau"), (110, 400, a1, 0.02, "DOP853")),
                  (f"inner C60 a1={a1:+d}", (60, 240, a1, 0.04, "DOP853"), (60, 240, a1, 0.02, "DOP853")),
                  (f"inner C110 a1={a1:+d}", (110, 400, a1, 0.04, "DOP853"), (110, 400, a1, 0.02, "DOP853")),
                  (f"samples C60 a1={a1:+d}", (60, 480, a1, 0.02, "DOP853"), (60, 240, a1, 0.02, "DOP853"))]
    for name, r1, r2 in pairs:
        c = compare(runs, r1, r2, tq)
        if c is None: continue
        worst, A, B = c
        good = np.isfinite(worst)
        def first_exceed(th):
            bad = good & (worst > th)
            return float(tq[bad][0]) if bad.any() else None
        res["comparisons"][name] = dict(runs=[str(r1), str(r2)],
                                        max_rel_diff_t_le_0_5=float(np.nanmax(worst[tq <= 0.5])),
                                        max_rel_diff_overlap=float(np.nanmax(worst)),
                                        first_t_diff_gt_1pct=first_exceed(0.01), first_t_diff_gt_5pct=first_exceed(0.05),
                                        table=[dict(t=float(tq[i]), worst=float(worst[i]),
                                                    **{f"{k}_1": float(A[k][i]) for k in ("metric_eig_min", "circle_scaled_min", "lam_max", "compat_wedge")},
                                                    **{f"{k}_2": float(B[k][i]) for k in ("metric_eig_min", "circle_scaled_min", "lam_max", "compat_wedge")})
                                               for i in range(0, len(tq), 6) if good[i]])
    # circle log-slope (ALC test) in the trusted window of the highest level
    sl = {}
    for a1 in (1, -1):
        k = (110, 400, a1, 0.02, "DOP853")
        if k in runs:
            t, s = series(runs[k]); ok = (s["compat_wedge"] < 1e-3) & (t > 0.1)
            if ok.sum() >= 3:
                sl[f"a1={a1:+d}"] = dict(t_range=[float(t[ok][0]), float(t[ok][-1])],
                                         circle_min_logslope=float(np.polyfit(np.log(t[ok]), np.log(s["circle_scaled_min"][ok]), 1)[0]),
                                         circle_max_logslope=float(np.polyfit(np.log(t[ok]), np.log(s["circle_scaled_max"][ok]), 1)[0]))
    res["circle_log_slopes_trusted_window_C110"] = sl
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(SCR, "analysis143.json"), "w"), indent=1, default=str)
    for n, c in res["comparisons"].items():
        print(f"{n:28s} t<=0.5 max {c['max_rel_diff_t_le_0_5']:.2e}  overlap max {c['max_rel_diff_overlap']:.2e}  >1% at {c['first_t_diff_gt_1pct']}  >5% at {c['first_t_diff_gt_5pct']}")
    for k, r in res["runs"].items(): print(k, f"t_end={r['t_end']:.4f}", "compat<1e-3 until", r["last_t_compat_below_1em3"])
    print(json.dumps(sl))


if __name__ == "__main__":
    main()
