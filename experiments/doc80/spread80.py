"""Higgs matching-method spread: where does Buttazzo-v4 ('doc60') vs SMDR come from?
Hybrid matchings: start from v4 and swap in ONE group of SMDR MS-bar(Q=M_t) quantities at a time
(gauge g3 / g2 / gY, y_t with its inverse M_t(y_t), lambda with its inverse M_h(lambda), y_b + y_tau),
then re-solve exact unification for the same doc-77 Spec (loop-EWSB, 2L soft).  Nothing is tuned.
Question/framework: Shawn Dykes.  Conditional on the doc 75 assumptions."""
import json, os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75"))
import h75                      # noqa: E402
import route2_run as R2         # noqa: E402
from h75 import T               # noqa: E402
import common as C              # noqa: E402  (open_routes_72/common.py, on path via h75)
_th = C._th
V4 = C._ORIG
SM = (C._smdr,
      lambda yt, alpha_s=0.1180: 172.5 + (yt - C.SMDR["yt"][0] + 0.00042 * (alpha_s - 0.1180) / 0.0007) / C.SMDR["yt"][1],
      lambda lam, Mt: 125.1 + (lam - C.SMDR["lambda"][0] - C.SMDR["lambda"][2] * (Mt - 172.5)) / C.SMDR["lambda"][1])

GROUPS = {"none": (), "g3": ("g3",), "g2": ("g2",), "gY": ("gY",), "gauge": ("g3", "g2", "gY"),
          "yt": ("yt",), "lambda": ("lambda",), "yb_ytau": ("yb", "ytau"),
          "all": ("g3", "g2", "gY", "yt", "lambda", "yb", "ytau")}


def install(group):
    keys = GROUPS[group]
    def ms(p):
        a, b = V4[0](p), SM[0](p)
        return {k: (b[k] if k in keys else a[k]) for k in a}
    _th.msbar_at_Mt = ms
    _th.Mt_from_yt = SM[1] if "yt" in keys else V4[1]
    _th.Mh_from_lambda = SM[2] if "lambda" in keys else V4[2]


def job(a):
    tag, group, spd = a
    install(group)
    orig = C.set_matching
    C.set_matching = lambda mode="doc60": None      # keep the hybrid installed inside R2.unif
    R2.set_matching = C.set_matching
    try:
        r = R2.unif(T.Spec(**spd), "hybrid", 0.1180, lo=3e3, hi=4e4, n=7)
    finally:
        C.set_matching = orig
    keep = {k: r.get(k) for k in ("ok", "M_S", "Mt", "Mh", "tanb", "Lambda")}
    return dict(tag=tag, group=group, res=h75.clean(keep))


def couplings_table():
    p = _th.Phys(Mt=172.5, Mh=125.1, alpha_s=0.1180)
    a, b = V4[0](p), SM[0](p)
    return {k: (a[k], b[k], b[k] - a[k]) for k in a}


if __name__ == "__main__":
    r77 = json.load(open(os.path.join(HERE, "..", "doc77", "results_rerun77.json")))
    pts = sys.argv[1:] or ["b2_0.3_-0.6", "r2_0.5_0"]
    jobs = [(t, g, r77[t]["v4_ewsb2"]["spec"]) for t in pts for g in GROUPS]
    tab = couplings_table()
    for k, (a, b, d) in tab.items():
        print("%-7s v4=%.6f smdr=%.6f diff=%+.6f (%+.3f%%)" % (k, a, b, d, 100 * d / a), flush=True)
    with Pool(min(8, len(jobs))) as p:
        out = p.map(job, jobs)
    for o in out:
        r = o["res"]
        print(o["tag"], "%-8s" % o["group"], ("M_S=%.0f Mt=%.2f Mh=%.2f" % (r["M_S"], r["Mt"], r["Mh"])) if r.get("ok") else "FAILED", flush=True)
    json.dump({"couplings_at_Mt": tab, "runs": out}, open(os.path.join(HERE, "results_spread80.json"), "w"), indent=1, default=float)
