"""Doc 90: relic density (micrOMEGAs, doc 81 driver) along the bino-stau crossover that appears once tan(beta) is solved
from the H_d condition (hdscan90): is there a neutral-LSP strip with Omega h^2 = 0.12?  Framework / questions: Shawn Dykes."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "doc81"))
import ss_hd90 as S              # noqa: E402
from scan81 import relic         # noqa: E402
M12 = 8228.67
S.D83["grid"] = dict(S.D83["r2_0.5_0"])
pts = json.load(open(os.path.join(HERE, "results_hdscan90.json")))
out = []
for o in pts:
    if o["ok"] and o["m0"] in (0.7, 0.8, 0.9, 1.0) and -0.4 <= o["A0"] <= 0.6:
        S.PT["grid"] = (o["m0"], o["A0"])
        r = S.run("grid", o["tanb_MZ"], M12, keep=True, at_lambda=False)
        fn = os.path.join(HERE, "slha", "hd_grid_%.3f.slha" % o["tanb_MZ"])
        rr = relic(fn)
        q = dict(m0=o["m0"], A0=o["A0"], stau1=o["stau1"], chi1=o["chi1"], dm=o["stau1"] - o["chi1"], **rr)
        out.append(q); print(q, flush=True)
json.dump(out, open(os.path.join(HERE, "results_relic90.json"), "w"), indent=1, default=float)
print("min Omega h^2 among bino-LSP points:", min((q.get("omega_full") or 1e9) for q in out if q["dm"] > 0))
