"""Write the SOFTSUSY SLHA spectra for doc 80's bino-LSP window points (same setup as lsp80.py: doc-75 (0.5,0)
point's M12, tan beta, Lambda; loop EWSB; 2L soft running).  Framework/questions: Shawn Dykes."""
import json, os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc77"))
from ss77 import TEMPLATE, SOFTPOINT, load_point   # noqa: E402

POINTS = [(0.9, 0.0), (0.9, -0.6), (1.0, -0.6), (0.75, -0.6), (0.75, 0.0)]   # last two: stau-LSP neighbours (control)
if __name__ == "__main__":
    b, R, i = load_point("results_route2.json", 1)
    M12 = R["M_S"] / i["MS_over_M12"]
    meta = dict(M12=M12, tanb=R["tanb"], Lambda=R["Lambda"], points=[])
    for m0, A0 in POINTS:
        inp = TEMPLATE.format(alpha_s=0.1180, mt=172.57, m0=m0 * M12, m12=M12, tanb=R["tanb"], A0=A0 * M12, Lam=R["Lambda"])
        env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
        p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=900)
        fn = "slha/p_m0_%.2f_A0_%+.1f.slha" % (m0, A0)
        open(os.path.join(HERE, fn), "w").write(p.stdout)
        meta["points"].append(dict(m0=m0, A0=A0, file=fn))
        print(fn, len(p.stdout), flush=True)
    json.dump(meta, open(os.path.join(HERE, "slha/points81.json"), "w"), indent=1)
