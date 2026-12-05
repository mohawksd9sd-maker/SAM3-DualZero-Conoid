"""Doc 140 disclosed follow-up: the registered 400-sample Monte Carlo (way 2) missed the 3-standard-error band for one block
(HH_0, -3.17 SE) of one comparison mode (rate 2.17891). This reruns way 2 for that mode with an independent seed and 3000
samples. It does not change the registered run or rule; both are reported. Originator: Shawn Dykes."""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import light140 as L
import run140A as RA
WORK = os.environ.get("WORK140", "/workspace/sam3-light-work")
RA.rng = np.random.default_rng(1402)
lam = (-7 + 129 ** 0.5) / 2
md = L.mode_hom((4, 0), lam)
fr1, _ = L.schur_fractions(md["Ahat"])
frm, se, prof, w2, imag = RA.mc_fractions(md, n=3000)
z = {k: (frm[k] - fr1[k]) / se[k] for k in se if se[k] > 1e-20 and fr1[k] > 1e-20}
out = dict(mode="rate2.17891", n=3000, seed=1402, way1=fr1, way2=frm, se=se, z=z, agree_3se={k: abs(v) <= 3 for k, v in z.items()})
json.dump(out, open(os.path.join(WORK, "followup.json"), "w"), indent=1)
L.checkpoint(f"follow-up MC rate2.17891 n=3000: z-scores { {k: round(v, 2) for k, v in z.items()} }")
