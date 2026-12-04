"""Doc 88: run vac88.ccb on the valid coarse-scan points (and the five benchmark points).  Framework: Shawn Dykes."""
import json, os, sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import vac88, scan88   # noqa: E402


def job(p):
    m0, A0 = p
    fn = os.path.join(HERE, "slha", "p_%.3f_%+.3f.slha" % (m0, A0))
    if not os.path.exists(fn):
        scan88.point((m0, A0))
    try:
        r = vac88.ccb(open(fn).read())
    except Exception as e:
        r = dict(error=str(e))
    r.update(m0=m0, A0=A0)
    return r


if __name__ == "__main__":
    d = json.load(open(os.path.join(HERE, "results_scan88_coarse.json")))
    pts = [(r["m0"], r["A0"]) for r in d["rows"] if r["valid"]]
    pts += [(0.75, -0.2), (0.3, -0.6), (0.5, 0.0), (0.8, -0.6), (0.0, 0.0), (0.15, -0.5), (0.45, -0.7), (0.05, -0.5), (0.25, -0.65)]
    pts = sorted(set(pts))
    out = []
    with Pool(8) as pool:
        for r in pool.imap_unordered(job, pts):
            out.append(r)
            print(json.dumps({k: r.get(k) for k in ("m0", "A0", "deeper", "S_straight", "S", "mutanb", "KY_mutanb_max", "error")}, default=float), flush=True)
            json.dump(sorted(out, key=lambda r: (r["m0"], r["A0"])), open(os.path.join(HERE, "results_vac88.json"), "w"), indent=1, default=float)
