"""Doc 88: fine delta scan of the literal spectral boundary (sign s = -1, both r_i variants) around the stau/bino
crossover, then micrOMEGAs relic81 (doc 81 driver) on the bino-LSP and near-degenerate points.  Framework: Shawn Dykes."""
import json, os, sys, subprocess, re
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "doc81"))
import bc88   # noqa: E402
from scan81 import relic   # noqa: E402


def job(a):
    var, d = a
    r = bc88.run(var, d, -1)
    if r["valid"]:
        fn = os.path.join(HERE, "slha", "bc_%s_%+.3f_%+d.slha" % (var, d, -1))
        r.update(relic(fn))
    return r


if __name__ == "__main__":
    pts = [(v, float(d)) for v in ("ncmssm", "higgs_doubled") for d in np.round(np.concatenate([np.arange(-0.04, 0.12, 0.02), [0.2, 0.3, 0.4]]), 3)]
    out = []
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        for r in p.imap_unordered(job, pts):
            out.append(r)
            print(r["var"], "%+.2f" % r["delta"], r["valid"], r.get("lsp"), "stau1-chi1=%.0f chi1=%.0f Omega=%s (nocoann %s)" % (r.get("stau1", 0) - r.get("chi1", 0), r.get("chi1", 0), r.get("omega_full"), r.get("omega_nocoann")), flush=True)
            json.dump(sorted(out, key=lambda r: (r["var"], r["delta"])), open(os.path.join(HERE, "results_bcfine88.json"), "w"), indent=1, default=float)
