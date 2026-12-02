"""Doc 83 checks of gauge2l83 against the repo's own RGEs and thresholds (no external numbers).
Framework: Shawn Dykes."""
import json, math, os, sys
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "open_routes_72"))
import gauge2l83 as G      # noqa: E402
import common              # noqa: E402,F401
import thr72 as T          # noqa: E402
import two_loop_higgs as th   # noqa: E402
import susy_spectral as ss    # noqa: E402
out = {}
bS, BS, yS = G.total("SM"); bM, BM, yM = G.total("MSSM")
out["b_SM"] = [str(x) for x in bS]; out["b_MSSM"] = [str(x) for x in bM]
# repo SM two-loop gauge beta (gY non-GUT normalisation) -> GUT-normalised coefficients by finite differences
def sm2(s):
    return th.sm_beta(s, 2) - th.sm_beta(s, 1)
k2 = 1 / (16 * math.pi ** 2) ** 2
rng = np.random.default_rng(83)
err_sm, err_mssm = 0.0, 0.0
for _ in range(5):
    gY, g2, g3, yt, yb, yl = rng.uniform(0.3, 1.0, 6)
    g1 = gY * math.sqrt(5 / 3)
    d = sm2([gY, g2, g3, yt, yb, yl, 0.13])
    gg = [g1 * g1, g2 * g2, g3 * g3]
    for i, gi in enumerate([g1, g2, g3]):
        pred = gi ** 3 * k2 * (sum(float(BS[i][j]) * gg[j] for j in range(3)) - float(yS["t"][i]) * yt ** 2
                               - float(yS["b"][i]) * yb ** 2 - float(yS["tau"][i]) * yl ** 2)
        rep = d[i] * (math.sqrt(5 / 3) if i == 0 else 1.0)
        err_sm = max(err_sm, abs(pred - rep) / abs(rep))
    s = [g1, g2, g3, yt, yb, yl, 0.0]
    dm = T.st.mssm_rhs2(0.0, s, 1e9)[:3]
    one = np.array([g1, g2, g3]) ** 3 * np.array([float(x) for x in bM]) / (16 * math.pi ** 2)
    for i, gi in enumerate([g1, g2, g3]):
        pred = gi ** 3 * k2 * (sum(float(BM[i][j]) * gg[j] for j in range(3)) - float(yM["t"][i]) * yt ** 2
                               - float(yM["b"][i]) * yb ** 2 - float(yM["tau"][i]) * yl ** 2)
        err_mssm = max(err_mssm, abs(pred - (dm[i] - one[i])) / abs(dm[i] - one[i]))
out["max_rel_err_two_loop_SM_vs_repo"] = err_sm
out["max_rel_err_two_loop_MSSM_vs_repo"] = err_mssm
out["B_SM"] = [[str(x) for x in r] for r in BS]; out["B_MSSM"] = [[str(x) for x in r] for r in BM]
out["yuk_SM"] = {k: [str(x) for x in v] for k, v in yS.items()}; out["yuk_MSSM"] = {k: [str(x) for x in v] for k, v in yM.items()}
# one-loop log dependence vs BGSS fg (thr72): d(alpha^-1 shift)/d ln m for each mass parameter
sp0 = T.Spec(xt=-1.0, mQ=1.05, mU=0.95, mD=0.98, msf=1.15, M1=0.35, M2=0.6, M3=1.3, mu=0.52, mA=0.47, msl=0.43)
sm = dict(gY=0.36, g2=0.64, g3=1.03, yt=0.80, yb=0.01, ytau=0.01)
def shift_bgss(sp):
    r = T.thresholds72(sm, 60.0, sp, 1e4)
    g = [sm["gY"] * math.sqrt(5 / 3), sm["g2"], sm["g3"]]
    return [4 * math.pi / (gi * r["fg%d" % (i + 1)]) ** 2 - 4 * math.pi / gi ** 2 for i, gi in enumerate(g)]
def shift_ours(sp):
    g = [sm["gY"] * math.sqrt(5 / 3), sm["g2"], sm["g3"]]
    return G.delta_alpha_inv(sp, 60.0, g, 0.8, 0.5, 0.4, two_loop=False)[0]
import dataclasses
worst = 0.0
rows = {}
for name in ("mQ", "mU", "mD", "msf", "msl", "M2", "M3", "mu", "mA"):
    h = 1e-4
    up = dataclasses.replace(sp0, **{name: getattr(sp0, name) * math.exp(h)})
    dn = dataclasses.replace(sp0, **{name: getattr(sp0, name) * math.exp(-h)})
    db = [(a - b) / (2 * h) for a, b in zip(shift_bgss(up), shift_bgss(dn))]
    do = [(a - b) / (2 * h) for a, b in zip(shift_ours(up), shift_ours(dn))]
    rows[name] = dict(bgss=db, ours=do)
    worst = max(worst, max(abs(a - b) / (abs(a) + 1e-3) for a, b in zip(db, do)))
out["one_loop_log_derivatives"] = rows
out["max_rel_diff_one_loop_logs_vs_BGSS"] = worst
c_b = shift_bgss(dataclasses.replace(sp0, mQ=1, mU=1, mD=1, msf=1, msl=1, M2=1, M3=1, mu=1, mA=1))
c_o = shift_ours(dataclasses.replace(sp0, mQ=1, mU=1, mD=1, msf=1, msl=1, M2=1, M3=1, mu=1, mA=1))
out["constants_all_masses_equal_Q"] = dict(bgss=c_b, ours=c_o)
json.dump(out, open(os.path.join(HERE, "results_check83.json"), "w"), indent=1, default=str)
print(json.dumps({k: out[k] for k in ("b_SM", "b_MSSM", "max_rel_err_two_loop_SM_vs_repo", "max_rel_err_two_loop_MSSM_vs_repo",
                                      "max_rel_diff_one_loop_logs_vs_BGSS", "constants_all_masses_equal_Q")}, indent=1, default=str))
