"""Doc 83: doc 82 unification loop (full SMDR at M_t, one EW input set, M_h self-consistent) with the gauge
thresholds at M_S upgraded by the two-loop logarithms of gauge2l83 (checked in check83.py).  Same spectra,
same 3-loop running, same lambda / y_t thresholds as doc 82.  Baseline fixed in inputs83_DECISION.md.
Jobs: full:base, full:base@Qhalf, full:base@Qtwo, v4mw:base ; optional suffix '+1L' disables the 2L gauge logs.
Fixes the doc 82 storage bug: M_S_phys = M_S(Q)/c.  Framework: Shawn Dykes."""
import json, math, os, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
D82 = os.path.join(HERE, "..", "doc82")
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75"))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
sys.path.insert(0, D82)
sys.path.insert(0, HERE)
import h75                      # noqa: E402
import route2_run as R2         # noqa: E402
from h75 import T               # noqa: E402
import common as C              # noqa: E402
from rerun76 import MASS        # noqa: E402
import smdr82                   # noqa: E402
import gauge2l83 as G2          # noqa: E402
_th = C._th
TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]
QV = {"": (1.0, (2e3, 4e4)), "Qhalf": (0.5, (1e3, 2e4)), "Qtwo": (2.0, (4e3, 8e4))}
_T72 = T.thresholds72
LAST = {}


def thresholds83(sm, tanb, sp, M_S):
    r = dict(_T72(sm, tanb, sp, M_S))
    sb, cb = tanb / math.sqrt(1 + tanb ** 2), 1 / math.sqrt(1 + tanb ** 2)
    g = [sm["gY"] * math.sqrt(5 / 3) * r["fg1"], sm["g2"] * r["fg2"], sm["g3"] * r["fg3"]]
    yt = sm["yt"] / sb * (1 + r["dyt"] + r["dyt2"])
    yb = sm["yb"] * (1 + r["d_ne_b"]) / (cb * (1 + r["Delta_b"]))
    ytau = sm["ytau"] / (cb * (1 + r["Delta_tau"]))
    _, d2 = G2.delta_alpha_inv(sp, tanb, g, yt, yb, ytau, two_loop=True)
    for i in range(3):
        a = g[i] ** 2 / (4 * math.pi)
        r["fg%d_1L" % (i + 1)] = r["fg%d" % (i + 1)]
        r["fg%d" % (i + 1)] = r["fg%d" % (i + 1)] / math.sqrt(1 + d2[i] * a)
        r["d2_%d" % (i + 1)] = d2[i]
    LAST.clear(); LAST.update(r)
    return r


def job(a):
    tag, method, spd = a
    t0 = time.time()
    one_loop = method.endswith("+1L")
    meth, _, qv = method.replace("+1L", "").partition("@")
    kind, scheme = meth.split(":")
    c, rng = QV[qv]
    spd = {k: (x / c if k in MASS else x) for k, x in spd.items()}
    G = smdr82.Grid(scheme)
    if kind == "full":
        G.install(_th)
    else:
        _th.msbar_at_Mt = lambda p: C._ORIG[0](type(p)(**{**p.__dict__, "MW": G.val("MW", p.Mt, G.Mh_guess)}))
        _th.Mh_from_lambda, _th.Mt_from_yt = C._ORIG[2], C._ORIG[1]
    C.set_matching = lambda mode="doc60": None
    R2.set_matching = C.set_matching
    T.thresholds72 = _T72 if one_loop else thresholds83
    hist, r = [], None
    for it in range(4):
        r = R2.unif(T.Spec(**spd), "doc83", 0.1180, lo=rng[0], hi=rng[1], n=9)
        if not r.get("ok"):
            break
        hist.append(dict(Mh_guess=G.Mh_guess, M_S_phys=r["M_S"] / c, Mt=r["Mt"], Mh=r["Mh"]))
        done = abs(r["Mh"] - G.Mh_guess) < 0.01
        G.Mh_guess = r["Mh"]
        if done:
            break
    keep = {k: r.get(k) for k in ("ok", "M_S", "Mt", "Mh", "tanb", "Lambda", "fg1", "fg2", "fg3", "dyt", "dyt2", "lam")} if r else {"ok": False}
    if keep.get("ok"):
        keep["M_S_phys"] = keep["M_S"] / c          # doc 83 fix: M_S(Q) is the matching scale Q = c * M_S_phys
        keep["MW_at_solution"] = G.val("MW", keep["Mt"], keep["Mh"])
        # 2L gauge pieces at the final solution point
        if not one_loop:
            for k in ("fg1_1L", "fg2_1L", "fg3_1L", "d2_1", "d2_2", "d2_3"):
                keep[k] = LAST.get(k)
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
