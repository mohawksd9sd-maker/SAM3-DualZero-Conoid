"""Doc 77 items (1)-(2): re-solve exact unification for the doc-76 points
  'v4_ewsb1'  : Buttazzo-v4 matching, mu^2/m_A^2 shifted by SOFTSUSY's tree -> ONE-loop tadpole difference (Block SOFTSUSY 7 = 1)
  'v4_ewsb2'  : = doc 76 'ewsb1L' (shift with SOFTSUSY 7 = 2, i.e. one+two-loop tadpoles), recomputed for reference
  'smdr_ewsb2': SMDR matching on the v4_ewsb2 spectrum
  'smdr_Qhalf', 'smdr_Qtwo': SMDR with the matching scale at M_S/2 and 2 M_S (same physical spectrum)."""
import json, math, os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75"))
import h75                      # noqa: E402
import route2_run as R2         # noqa: E402
from h75 import T               # noqa: E402
from rerun76 import MASS        # noqa: E402


def shifted(soft2L, s):
    e = dict(soft2L)
    e["mu"] = math.copysign(math.sqrt(soft2L["mu"] ** 2 + s["mu"] ** 2 - s["mu2_tree"]), soft2L["mu"])
    e["mA"] = math.sqrt(soft2L["mA"] ** 2 + s["mA2"] - s["mA2_tree"])
    return e


def job(a):
    tag, var, spd, mode, rng = a
    r = R2.unif(T.Spec(**spd), mode, 0.1180, lo=rng[0], hi=rng[1], n=9)
    keep = {k: r.get(k) for k in ("ok", "M_S", "Mt", "Mh", "tanb", "Lambda", "pull_Mt", "pull_Mh")}
    return dict(tag=tag, var=var, mode=mode, spec=spd, res=h75.clean(keep))


if __name__ == "__main__":
    r76 = json.load(open(os.path.join(HERE, "..", "doc76", "results_rerun76.json")))
    ss = {r["tag"]: r for r in json.load(open(os.path.join(HERE, "results_ss77.json")))}
    jobs = []
    for tag, d in r76.items():
        s2l = d["soft2L"]["spec"]
        e1, e2 = shifted(s2l, ss[tag]["ewsb1"]), shifted(s2l, ss[tag]["ewsb2"])
        jobs.append((tag, "v4_ewsb1", e1, "doc60", (4e2, 4e4)))
        jobs.append((tag, "v4_ewsb2", e2, "doc60", (4e2, 4e4)))
        jobs.append((tag, "smdr_ewsb2", e2, "smdr", (4e2, 4e4)))
        for v, c, rng in (("smdr_Qhalf", 0.5, (2e2, 2e4)), ("smdr_Qtwo", 2.0, (8e2, 1e5))):
            jobs.append((tag, v, {k: (x / c if k in MASS else x) for k, x in e2.items()}, "smdr", rng))
    with Pool(8) as p:
        out = p.map(job, jobs)
    meta = {}
    for o in out:
        meta.setdefault(o["tag"], {"doc76_ewsb1L": r76[o["tag"]]["ewsb1L"]["res"]})[o["var"]] = o
        r = o["res"]
        print(o["tag"], o["var"], ("M_S=%.0f Mt=%.2f Mh=%.2f tanb=%.1f mA/MS=%.3f" % (r["M_S"], r["Mt"], r["Mh"], r["tanb"], o["spec"]["mA"])) if r.get("ok") else "FAILED", flush=True)
    json.dump(meta, open(os.path.join(HERE, "results_rerun77.json"), "w"), indent=1, default=float)
