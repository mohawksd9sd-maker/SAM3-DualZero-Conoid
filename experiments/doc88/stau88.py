"""Doc 88: non-degenerate stau threshold to the Higgs quartic at M_S [D].
The doc 72-83 pipeline (thr72) uses the degenerate-slepton BGSS stau term 2 h_tau^4 X^2 (1 - X^2/12), X = (A - mu tan b)/msl,
with one slepton mass msl.  At tan b ~ 60 the light stau_R makes the general form necessary:
    2 h_tau^4 Xt2 (F1(x) - Xt2/12 F2(x)),  Xt2 = (A_tau - mu tan b)^2/(m_L3 m_E3),  x = m_L3/m_E3
(same BGSS functions F1, F2 as the stop term already in thr72).  m_L3/M_S, m_E3/M_S, A_tau/M_S from our SOFTSUSY run
at the same (m0, A0) (scan88.point).  The difference is added at M_S with h75.mh_with on the converged doc 75-level
state; M_t and M_S are unchanged (lambda does not enter the unification solve).  Framework/questions: Shawn Dykes."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "higgs_routes_75")); sys.path.insert(0, os.path.join(HERE, "..", "open_routes_72"))
sys.path.insert(0, HERE)
import h75                                   # noqa: E402
from susy_thresholds import F1, F2            # noqa: E402
import scan88                                 # noqa: E402
from softsusy_2loop import parse_slha        # noqa: E402
K = 1 / (16 * math.pi ** 2)


def ss_ratios(m0, A0):
    scan88.point((m0, A0))
    b = parse_slha(open(os.path.join(HERE, "slha", "p_%.3f_%+.3f.slha" % (m0, A0))).read())
    ms = b["MSOFT"]; MS = math.sqrt(ms[(43,)] * ms[(46,)])
    return dict(mL=ms[(33,)] / MS, mE=ms[(36,)] / MS, Atau=b["AE"][(3, 3)] / MS, mu=b["HMIX"][(1,)] / MS)


def dlam(r, sp, rat, htau):
    MS, tb = r["M_S"], r["tanb"]
    mu = sp.mu * MS
    X = (sp.xt * 0 + 0)  # placeholder (not used)
    A_pipe = None
    Xd = (0.0 - mu * tb) / (sp.msl * MS)                         # pipeline term: A << mu tan b (A dropped in both, |A/mu tanb| < 3e-2)
    deg = 2 * htau ** 4 * Xd ** 2 * (1 - Xd ** 2 / 12)
    mL, mE = rat["mL"] * MS, rat["mE"] * MS
    Xt2 = (rat["Atau"] * MS - mu * tb) ** 2 / (mL * mE)
    gen = 2 * htau ** 4 * Xt2 * (F1(mL / mE) - Xt2 / 12 * F2(mL / mE))
    return K * (gen - deg) / 2, dict(Xd=Xd, Xt=math.sqrt(Xt2), x=mL / mE, deg=deg, gen=gen)   # /2: thr72 lam = lam_BGSS/2


if __name__ == "__main__":
    pts = []
    for f in ("results_route2.json", "results_route2_batch2.json"):
        for o in json.load(open(os.path.join(HERE, "..", "higgs_routes_75", f))):
            if o["ok"] and o["b"].get("mode", "doc60") == "doc60" and o["b"].get("alpha_s", 0.118) == 0.118:
                pts.append((o["b"]["m0"], o["b"]["A0"], o["result"]))
    for f in ("results_valid88.json", "results_valid88b.json"):
        p = os.path.join(HERE, f)
        if os.path.exists(p):
            for o in json.load(open(p)):
                if o["ok"]:
                    pts.append((o["b"]["m0"], o["b"]["A0"], o["result"]))
    out = []
    for m0, A0, r in pts:
        st = h75.state(r)
        low, hi, sm, thr, sp = st
        htau = sm["ytau"] / (1 + thr.get("Delta_tau", 0.0))
        rat = ss_ratios(m0, A0)
        dl, info = dlam(r, sp, rat, htau)
        mh0, _ = h75.mh_with(r, 0.0, st)
        mh1, _ = h75.mh_with(r, dl, st)
        row = dict(m0=m0, A0=A0, Mh75=r["Mh"], Mt75=r["Mt"], M_S75=r["M_S"], Mh_check=mh0, dlam=dl, dMh=mh1 - mh0, htau=htau,
                   msl_pipe=sp.msl, mL=rat["mL"], mE=rat["mE"], **info)
        out.append(row)
        print("%.2f %+.2f  msl=%.3f mL=%.3f mE=%.3f  Xd=%.1f Xgen=%.1f  dlam=%.2e  dMh=%+.3f  (Mh75 %.3f check %.3f)" % (
            m0, A0, sp.msl, rat["mL"], rat["mE"], info["Xd"], info["Xt"], dl, mh1 - mh0, r["Mh"], mh0), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_stau88.json"), "w"), indent=1, default=float)
