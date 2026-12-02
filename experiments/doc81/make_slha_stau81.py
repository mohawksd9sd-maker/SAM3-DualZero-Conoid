"""SOFTSUSY SLHA spectra for the five doc 76/77 stau-LSP points (loop EWSB, 2L soft; same inputs as ss77.run with
ewsb_loops=2), to compute the stau freeze-out yield ourselves instead of using the Pradler-Steffen kappa range.
Framework/questions: Shawn Dykes."""
import os, sys, subprocess, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc77"))
from ss77 import TEMPLATE, SOFTPOINT, POINTS, load_point   # noqa: E402
meta = []
for tag, f, idx in POINTS:
    b, R, i = load_point(f, idx)
    M12 = R["M_S"] / i["MS_over_M12"]
    inp = TEMPLATE.format(alpha_s=0.1180, mt=172.57, m0=b["m0"] * M12, m12=M12, tanb=R["tanb"], A0=b["A0"] * M12, Lam=R["Lambda"])
    env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
    p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=900)
    fn = "slha/stau_%s.slha" % tag
    open(os.path.join(HERE, fn), "w").write(p.stdout)
    meta.append(dict(tag=tag, m0=b["m0"], A0=b["A0"], M12=M12, tanb=R["tanb"], Lambda=R["Lambda"], file=fn))
    print(fn, flush=True)
json.dump(meta, open(os.path.join(HERE, "slha/points_stau81.json"), "w"), indent=1)
