"""Charged-stau LSP: is there a neutralino LSP inside the same universal boundary (m0, A0 at Lambda, M12, mu>0),
using only the boundary parameters the model already has (m0/M12 and A0/M12 are [C] in doc 75)?
SOFTSUSY 4.1.13 physical masses (Block MASS), loop EWSB, 2L soft running, at the doc-75 (0.5, 0) point's
M12, tan beta and Lambda.  Question/framework: Shawn Dykes.  Conditional on the doc 75 assumptions."""
import json, os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc77"))
import ss77                                      # noqa: E402
from ss77 import TEMPLATE, parse_slha, SOFTPOINT, load_point  # noqa: E402
import subprocess


def phys(m0, A0, M12, tanb, Lam):
    inp = TEMPLATE.format(alpha_s=0.1180, mt=172.57, m0=m0 * M12, m12=M12, tanb=tanb, A0=A0 * M12, Lam=Lam)
    env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
    p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=600)
    b = parse_slha(p.stdout)
    if "MASS" not in b:
        return dict(ok=False, why=[l for l in p.stdout.splitlines() if "roblem" in l or "rror" in l][:2])
    m = b["MASS"]
    sp = b.get("SPINFO", {})
    prob = [l.strip() for l in p.stdout.splitlines() if l.strip().startswith("3 ") or l.strip().startswith("4 ")]
    ms, hm = b["MSOFT"], b["HMIX"]
    MS = math.sqrt(ms[(43,)] * ms[(46,)])
    out = dict(ok=True, MS=MS, stau1=abs(m[(1000015,)]), chi1=abs(m[(1000022,)]), snutau=abs(m[(1000016,)]),
               cha1=abs(m[(1000024,)]), mA=abs(m.get((36,), float("nan"))), mu=hm[(1,)], problems=prob,
               mA2_run=hm[(4,)])
    out["lsp"] = min((("stau1", out["stau1"]), ("chi1", out["chi1"]), ("snutau", out["snutau"])), key=lambda x: x[1])[0]
    return out


if __name__ == "__main__":
    b, R, i = load_point("results_route2.json", 1)       # (0.5, 0): M12, tan b, Lambda from doc 75
    M12 = R["M_S"] / i["MS_over_M12"]
    rows = []
    for A0 in (0.0, -0.6):
        for m0 in (0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0):
            r = phys(m0, A0, M12, R["tanb"], R["Lambda"])
            r.update(m0=m0, A0=A0)
            rows.append(r)
            if r["ok"]:
                print("A0=%+.1f m0=%.2f MS=%.0f stau1=%.0f chi1=%.0f snu=%.0f mA=%.0f mu=%.0f LSP=%s %s" % (
                    A0, m0, r["MS"], r["stau1"], r["chi1"], r["snutau"], r["mA"], r["mu"], r["lsp"], r["problems"]), flush=True)
            else:
                print("A0=%+.1f m0=%.2f FAILED %s" % (A0, m0, r["why"]), flush=True)
    json.dump(dict(M12=M12, tanb=R["tanb"], Lambda=R["Lambda"], rows=rows), open(os.path.join(HERE, "results_lsp80.json"), "w"), indent=1)
