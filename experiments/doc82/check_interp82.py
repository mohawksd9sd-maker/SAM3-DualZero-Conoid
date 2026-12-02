"""Doc 82: interpolation error of the full-SMDR grid vs direct calc_fit calls at off-grid points (base scheme),
and the linear doc-72 SMDR fit at the same points for comparison.  Framework: Shawn Dykes."""
import json, os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import grid82, smdr82   # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "open_routes_72"))
import common as C      # noqa: E402
PTS = [(171.62, 125.04), (171.37, 124.31), (169.27, 127.13), (173.9, 122.6)]
if __name__ == "__main__":
    with Pool(4) as p:
        direct = p.map(lambda_ := grid82.point, [(t, h, None) for t, h in PTS])
    G = smdr82.Grid("base")
    out = []
    for (t, h), d in zip(PTS, direct):
        lin = C._smdr(C._th.Phys(Mt=t, Mh=h, alpha_s=0.1180))
        row = dict(Mt=t, Mh=h)
        for k in ("lambda", "yt", "g2", "gY", "g3", "yb", "ytau", "MW"):
            gi = G.val(k, t, h)
            row[k] = dict(direct=d[k], grid=gi, rel_err_grid=(gi - d[k]) / d[k],
                          rel_err_linear_fit=((lin[k] - d[k]) / d[k]) if k in lin else None)
        row["Mh_from_lambda_grid"] = G.Mh_from_lambda(d["lambda"], t)
        out.append(row)
        print(t, h, " ".join("%s:%.1e/%s" % (k, row[k]["rel_err_grid"], "%.1e" % row[k]["rel_err_linear_fit"] if row[k]["rel_err_linear_fit"] is not None else "-")
                             for k in ("lambda", "yt", "g2", "gY", "g3", "MW")), "Mh(inv)-Mh=%.1e" % (row["Mh_from_lambda_grid"] - h))
    json.dump(out, open(os.path.join(HERE, "results_interp82.json"), "w"), indent=1)
