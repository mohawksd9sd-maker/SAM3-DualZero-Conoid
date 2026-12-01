"""Like-for-like check of the Higgs matching spread: evaluate the Buttazzo-v4 fit at SMDR's OWN
electroweak point (MW = 80.349843 GeV, PDG convention, which SMDR v1.3 predicts from G_F, alpha, Delta alpha_had,
M_Z at M_t = 172.5, M_h = 125.1 -- log_172.5_125.1.txt), instead of v4's built-in reference MW = 80.384 GeV.
Also dw = +-1 (MW +-14 MeV) for the MW sensitivity.  No tuning to M_h.  Question/framework: Shawn Dykes."""
import json, os, sys
from dataclasses import replace
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spread80 as S            # noqa: E402
C, _th, h75, R2, T = S.C, S._th, S.h75, S.R2, S.T
MW_SMDR = 80.349843


def job(a):
    tag, MW, spd = a
    base = S.V4[0]
    _th.msbar_at_Mt = lambda p: base(replace(p, MW=MW))
    _th.Mt_from_yt, _th.Mh_from_lambda = S.V4[1], S.V4[2]
    C.set_matching = R2.set_matching = (lambda mode="doc60": None)
    r = R2.unif(T.Spec(**spd), "v4_MW", 0.1180, lo=3e3, hi=4e4, n=7)
    keep = {k: r.get(k) for k in ("ok", "M_S", "Mt", "Mh", "tanb")}
    return dict(tag=tag, MW=MW, res=h75.clean(keep))


if __name__ == "__main__":
    r77 = json.load(open(os.path.join(HERE, "..", "doc77", "results_rerun77.json")))
    pts = ["b2_0.3_-0.6", "r2_0.5_0"]
    p0 = _th.Phys(Mt=172.5, Mh=125.1, alpha_s=0.1180)
    a, b = S.V4[0](replace(p0, MW=MW_SMDR)), S.SM[0](p0)
    for k in ("g2", "gY", "g3"):
        print("%-3s v4@MW_SMDR=%.6f smdr=%.6f diff=%+.6f" % (k, a[k], b[k], b[k] - a[k]), flush=True)
    jobs = [(t, mw, r77[t]["v4_ewsb2"]["spec"]) for t in pts for mw in (MW_SMDR, 80.384 - 0.014, 80.384 + 0.014)]
    with Pool(len(jobs)) as p:
        out = p.map(job, jobs)
    for o in out:
        r = o["res"]
        print(o["tag"], "MW=%.6f" % o["MW"], ("M_S=%.0f Mt=%.2f Mh=%.2f" % (r["M_S"], r["Mt"], r["Mh"])) if r.get("ok") else "FAILED", flush=True)
    json.dump({"couplings_v4_at_MW_SMDR": {k: (a[k], b[k]) for k in a}, "runs": out},
              open(os.path.join(HERE, "results_spread80_mw.json"), "w"), indent=1, default=float)
