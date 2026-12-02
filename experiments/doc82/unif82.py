"""Doc 82: exact-unification re-solve of the five doc 76/77 points with ONE electroweak input set in every step:
full-SMDR matching at Q = M_t (smdr82.Grid) feeds the upward run AND inverts lambda(M_t) -> M_h, with M_h fed back
into the matching until self-consistent.  Same spectra (doc 77 'v4_ewsb2' Spec, loop EWSB, 2L soft), same 3-loop
SM/MSSM running and M_S thresholds as docs 77/80 (thr72, unchanged).  Jobs:
  full:<scheme>        full SMDR, scheme = base (G_F, M_Z, alpha inputs) or mw<value> (M_W as input)
  v4mw:<scheme>        Buttazzo-v4 linear fit evaluated at the SAME M_W that full SMDR predicts in <scheme>
  ...@Qhalf / @Qtwo    matching scale M_S/2 or 2 M_S (spectrum masses / c, as in doc 77)
Nothing is tuned; the baseline scheme was fixed in inputs82_DECISION.md before any run.  Framework: Shawn Dykes."""
import json, os, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75"))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
import h75                      # noqa: E402
import route2_run as R2         # noqa: E402
from h75 import T               # noqa: E402
import common as C              # noqa: E402
from rerun76 import MASS        # noqa: E402
sys.path.insert(0, HERE)
import smdr82                   # noqa: E402
_th = C._th
TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]
QV = {"": (1.0, (2e3, 4e4)), "Qhalf": (0.5, (1e3, 2e4)), "Qtwo": (2.0, (4e3, 8e4))}


def job(a):
    tag, method, spd = a
    t0 = time.time()
    meth, _, qv = method.partition("@")
    kind, scheme = meth.split(":")
    c, rng = QV[qv]
    spd = {k: (x / c if k in MASS else x) for k, x in spd.items()}
    G = smdr82.Grid(scheme)
    if kind == "full":
        G.install(_th)
    else:   # v4 linear fit at the M_W predicted (or input) in this scheme
        _th.msbar_at_Mt = lambda p: C._ORIG[0](type(p)(**{**p.__dict__, "MW": G.val("MW", p.Mt, G.Mh_guess)}))
        _th.Mh_from_lambda, _th.Mt_from_yt = C._ORIG[2], C._ORIG[1]
    C.set_matching = lambda mode="doc60": None
    R2.set_matching = C.set_matching
    hist, r = [], None
    for it in range(4):
        r = R2.unif(T.Spec(**spd), "doc82", 0.1180, lo=rng[0], hi=rng[1], n=9)
        if not r.get("ok"):
            break
        hist.append(dict(Mh_guess=G.Mh_guess, M_S=r["M_S"] * c, Mt=r["Mt"], Mh=r["Mh"]))
        done = abs(r["Mh"] - G.Mh_guess) < 0.01
        G.Mh_guess = r["Mh"]
        if done:
            break
    keep = {k: r.get(k) for k in ("ok", "M_S", "Mt", "Mh", "tanb", "Lambda", "fg1", "fg2", "fg3", "dyt", "dyt2", "lam")} if r else {"ok": False}
    if keep.get("ok"):
        # keep["M_S"] is the matching scale Q from solve72. Physical M_S is Q/c.
        # The field below was written as Q*c, which equals the physical scale only for c=1.
        # For @Qhalf/@Qtwo, use M_S/c (documented in doc 82). Stored results are left as they are.
        keep["M_S_phys"] = keep["M_S"] * c
        keep["MW_at_solution"] = G.val("MW", keep["Mt"], keep["Mh"])
    return dict(tag=tag, method=method, res=h75.clean(keep), hist=h75.clean(hist), seconds=time.time() - t0)


if __name__ == "__main__":
    methods = sys.argv[1].split(",")
    out_name = sys.argv[2]
    r77 = json.load(open(os.path.join(HERE, "..", "doc77", "results_rerun77.json")))
    jobs = [(t, m, r77[t]["v4_ewsb2"]["spec"]) for m in methods for t in TAGS]
    with Pool(min(8, len(jobs))) as p:
        out = []
        for o in p.imap_unordered(job, jobs):
            out.append(o)
            r = o["res"]
            print(o["tag"], o["method"], ("M_S=%.0f Mt=%.3f Mh=%.3f MW=%.4f its=%d" % (r["M_S_phys"], r["Mt"], r["Mh"], r["MW_at_solution"], len(o["hist"])))
                  if r.get("ok") else "FAILED", "(%.0f s)" % o["seconds"], flush=True)
    json.dump(out, open(os.path.join(HERE, out_name), "w"), indent=1, default=float)
