"""SAM-3 (originator: Shawn Dykes). Summary of numerics/tj_norms.json: growth of max_a ||T_j|| in j, and ||T_j|| * dist * / j."""
import json, numpy as np
d = json.load(open("../numerics/tj_norms.json")); out = dict(originator="Shawn Dykes", note="sector a=0 (trivial) excluded from maxima: H_i fails there (range residual ~0.66); it is never the argmax", rows={})
js = sorted(int(j) for j in d["by_j"])
for j in js:
    r = d["by_j"][str(j)]; sec = {int(a): s for a, s in r["sectors"].items() if a != "0"}
    am = max(sec, key=lambda a: sec[a]["normT"]); an = min(sec, key=lambda a: sec[a]["dist_to_root"])
    far = [s["normT"] for a, s in sec.items() if s["dist_to_root"] > 5]
    out["rows"][j] = dict(max_normT=sec[am]["normT"], argmax_a=am, nearest_a=an, dist=sec[an]["dist_to_root"], normT_x_dist_over_j=sec[am]["normT"] * sec[an]["dist_to_root"] / j,
                          max_normT_far_sectors_dist_gt5=max(far) if far else None, max_range_residual_a_ge_2=max(s["range_residual"] for s in sec.values()),
                          gain_median_nearest=sec[an]["random_gain_median"], share_median_nearest=sec[an]["share_along_ystar_median"])
x = np.array(js, float); y = np.array([out["rows"][j]["max_normT"] for j in js]); dd = np.array([out["rows"][j]["dist"] for j in js])
p = np.polyfit(np.log(x), np.log(y * dd), 1); out["fit_log(max_normT*dist)_vs_log_j"] = dict(slope=p[0], intercept=p[1])
q = np.polyfit(np.log(x), np.log(y), 1); out["fit_log(max_normT)_vs_log_j"] = dict(slope=q[0], intercept=q[1])
r_ = [out["rows"][j]["normT_x_dist_over_j"] for j in js]; out["normT_x_dist_over_j_range"] = [min(r_), max(r_)]
fr = [out["rows"][j]["max_normT_far_sectors_dist_gt5"] for j in js if out["rows"][j]["max_normT_far_sectors_dist_gt5"]]; out["far_sector_normT_range"] = [min(fr), max(fr)]
out["max_range_residual_a_ge_2"] = max(out["rows"][j]["max_range_residual_a_ge_2"] for j in js)
out["max_inv_err_nearest_sectors"] = max(d["sectors"][str(out["rows"][j]["nearest_a"])]["inv_err"] for j in js)
json.dump(out, open("../numerics/tj_analysis.json", "w"), indent=1)
for k in ("fit_log(max_normT*dist)_vs_log_j", "fit_log(max_normT)_vs_log_j", "normT_x_dist_over_j_range", "far_sector_normT_range", "max_range_residual_a_ge_2", "max_inv_err_nearest_sectors"): print(k, out[k])
for j in (6, 11, 17, 21, 23, 28, 36, 40): print(j, out["rows"][j])
