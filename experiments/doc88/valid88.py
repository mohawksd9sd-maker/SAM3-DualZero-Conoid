"""Doc 88: extra doc-75-level route-2 solves (own 1L soft running from the spectral boundary, tree EWSB, exact
unification, Buttazzo-v4 matching) at new (m0/M12, A0/M12) points, to map M_h, M_t across the plane.
Same code path as doc 75 batch 2 (route2_run.job, seed = converged (0.5, 0)).  Framework: Shawn Dykes."""
import json, os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75"))
import route2_run as R2   # noqa: E402

PTS = [(0.85, -0.6), (0.0, -0.6), (0.0, 0.4), (0.6, 0.4), (0.3, -1.0), (0.9, -0.3), (0.65, -0.45), (0.15, -0.3)]
if __name__ == "__main__":
    B = [dict(m0=m, A0=a, weights=False, seed="r2") for m, a in PTS]
    out = []
    with Pool(8) as p:
        for o in p.imap_unordered(R2.job, B):
            out.append(o)
            if o["ok"]:
                R = o["result"]
                print(o["b"]["m0"], o["b"]["A0"], "Xt^=%.3f M_S=%.0f Mt=%.3f Mh=%.3f tanb=%.2f mA/MS=%.3f" % (o["info"]["Xt_hat"], R["M_S"], R["Mt"], R["Mh"], R["tanb"], o["info"]["mA_over_MS"]), flush=True)
            else:
                print(o["b"]["m0"], o["b"]["A0"], "FAILED", o.get("reason"), o.get("info"), flush=True)
            json.dump(out, open(os.path.join(HERE, "results_valid88.json"), "w"), indent=1, default=float)
