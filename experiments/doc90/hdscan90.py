"""Doc 90: plane scan with the spectral H_d condition imposed inside SOFTSUSY at every point (tan beta solved, not fixed),
then Bs->mumu, b->s gamma with micrOMEGAs.  M12 = 8228.7 GeV (the (0.5,0) H_d solution, M_S = doc 83), Lambda = 7.428e15.
Framework / questions: Shawn Dykes."""
import json, os, sys
from multiprocessing import Pool
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ss_hd90 as S              # noqa: E402
M12 = 8228.67
S.D83["grid"] = dict(S.D83["r2_0.5_0"])


def point(a):
    m0, A0 = a
    S.PT["grid"] = (m0, A0)
    f = lambda t: (lambda r: r["hd"] if r["hd"] is not None and not r["bad"] else float("nan"))(S.run("grid", t, M12))
    grid = [62.0 - 0.5 * k for k in range(25)]
    vals = [f(t) for t in grid]
    br = [(x, y) for x, y, fx, fy in zip(grid[1:], grid[:-1], vals[1:], vals[:-1]) if fx == fx and fy == fy and fx * fy < 0]
    if not br:
        return dict(m0=m0, A0=A0, ok=False)
    tb = brentq(f, br[0][0], br[0][1], xtol=2e-3)
    low = S.run("grid", tb, M12, at_lambda=False)
    return dict(m0=m0, A0=A0, ok=not low["bad"], tanb_MZ=tb, tanb_MS=low.get("tanb_Q"), M_S=low.get("M_S"), **{k: low.get(k) for k in ("mA", "stau1", "chi1", "gluino", "stop1", "h")})


if __name__ == "__main__":
    pts = [(round(0.1 * i, 2), round(-1.2 + 0.2 * j, 2)) for i in range(13) for j in range(13)]
    with Pool(8) as p:
        out = p.map(point, pts)
    S.PT["grid"] = None
    for o in out:
        if o["ok"]:
            S.PT["grid"] = (o["m0"], o["A0"])
            r = S.run("grid", o["tanb_MZ"], M12, keep=True, at_lambda=False)
            o.update({k: r.get(k) for k in ("bsg", "bsmumu", "damu")})
            o["bsmumu_norm"] = o["bsmumu"] / 3.41289e-9 * 3.64 if o.get("bsmumu") else None
    ok = [o for o in out if o["ok"]]
    exc = [o for o in ok if o["bsmumu_norm"] and o["bsmumu_norm"] > 3.8685]
    print("valid %d / %d ; Bs->mumu excluded %d ; bino LSP %d" % (len(ok), len(out), len(exc), sum(o["chi1"] < o["stau1"] for o in ok)))
    for o in sorted(ok, key=lambda o: (o["m0"], o["A0"])):
        print("%.1f %+.1f tanb(MS)=%.2f mA=%.0f stau1=%.0f Bs=%.3f%s" % (o["m0"], o["A0"], o["tanb_MS"], o["mA"], o["stau1"], o["bsmumu_norm"], " X" if o in exc else ""))
    json.dump(out, open(os.path.join(HERE, "results_hdscan90.json"), "w"), indent=1, default=float)
