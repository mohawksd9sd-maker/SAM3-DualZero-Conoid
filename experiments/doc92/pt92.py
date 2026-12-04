"""Doc 92 part B: if the f2 Lambda^2 scalar term cancels (part A, mechanism M3 'graded / supertrace bosonic trace'),
the doc 88 spectral line collapses to its delta = 0 point.  Here that point is recomputed CONSISTENTLY with doc 90:
BvdBvS non-universal soft terms at Lambda (doc 88 bc88.coeffs, NCMSSM r_i [R]), trilinear sign s = -1 (s = +1 has an
H+- tachyon, doc 88) and normalisation [U], tan(beta) solved from the spectral H_d condition 11 y_b^2 + y_tau^2 = (20/3) g_2^2
at Lambda inside SOFTSUSY (doc 90 method B), M12 fixed so that M_S equals the doc 83 (0.5, 0) value [A, as doc 88].
Framework / questions: Shawn Dykes."""
import json, math, os, re, subprocess, sys
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
for d in ("doc76", "doc88", "doc81"):
    sys.path.insert(0, os.path.join(EXP, d))
from softsusy_2loop import TEMPLATE, parse_slha, SOFTPOINT   # noqa: E402
import scan88, bc88                                          # noqa: E402
from scan81 import relic                                     # noqa: E402
D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
R = D83["r2_0.5_0"]; LAM, MS_T = R["Lambda"], R["M_S_phys"]
DB = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc90", "results_db90.json"))) if o["name"] == "base"}["r2_0.5_0"]
MT, AS, MB, MTAU = 172.60, 0.1180, 4.183, 1.77686
NCM = bc88.VARIANTS["ncmssm"]


def blocks(out):
    bl = re.split(r"\n(?=Block )", out)
    def blk(name):
        return next((b for b in bl if b.startswith("Block " + name + " ") or b.startswith("Block " + name + "\n")), "")
    def val(b, key):
        for l in b.splitlines()[1:]:
            t = l.split("#")[0].split()
            if len(t) >= len(key) + 1 and all(int(t[i]) == key[i] for i in range(len(key))):
                return float(t[len(key)])
        return None
    return blk, val


def run(tanb, M12, delta=0.0, sgn=-1, anorm=1.0, mb=MB, mtau=MTAU, at_lambda=False, keep=None):
    c, a = bc88.coeffs(**NCM)
    m2 = {k: (v + delta) * M12 * M12 for k, v in c.items()}
    mm = {k: math.sqrt(v) for k, v in m2.items()}
    At, Atau = sgn * anorm * a["t"] * M12, sgn * anorm * a["tau"] * M12
    inp = TEMPLATE.format(alpha_s=AS, mt=MT, m0=mm["L"], m12=M12, tanb=tanb, A0=At, Lam=LAM)
    inp = inp.replace("    5   4.180000000e+00", "    5   %.6e" % mb).replace("    7   1.776860000e+00", "    7   %.6e" % mtau)
    ext = ["   11   %.6e" % At, "   12   %.6e" % At, "   13   %.6e" % Atau, "   21   %.6e" % m2["H"], "   22   %.6e" % m2["H"]]
    for rng, k in ((range(31, 34), "L"), (range(34, 37), "E"), (range(41, 44), "Q"), (range(44, 47), "U"), (range(47, 50), "D")):
        ext += ["   %d   %.6e" % (i, mm[k]) for i in rng]
    inp = inp.replace("Block EXTPAR\n", "Block EXTPAR\n" + "\n".join(ext) + "\n")
    if at_lambda:
        inp = inp.replace("Block MODSEL\n    1    1\n", "Block MODSEL\n    1    1\n   12   %.6e\n" % LAM)
    env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
    out = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=600).stdout
    spi = out.split("Block SPINFO")[1].split("Block")[0] if "Block SPINFO" in out else ""
    bad = any(re.match(r"^\s+4\s", l) for l in spi.splitlines())
    blk, val = blocks(out)
    g2, yb, ytau = val(blk("gauge"), (2,)), val(blk("yd"), (3, 3)), val(blk("ye"), (3, 3))
    res = dict(tanb_in=tanb, bad=bad, flags=[l.split("#")[0].strip()[1:].strip() for l in spi.splitlines() if re.match(r"^\s+[34]\s", l)],
               hd=(11 * yb * yb + ytau * ytau - 20 / 3 * g2 * g2) if None not in (g2, yb, ytau) else None, g2=g2, yb=yb, ytau=ytau)
    b = parse_slha(out)
    if "MASS" in b:
        m = b["MASS"]
        res.update({v: abs(m.get((k,), float("nan"))) for k, v in scan88.NAMES.items()})
        res["tanb_Q"] = b.get("HMIX", {}).get((2,)); res["mu"] = b.get("HMIX", {}).get((1,))
        ms = b.get("MSOFT", {})
        if (43,) in ms and (46,) in ms:
            res["M_S"] = math.sqrt(abs(ms[(43,)] * ms[(46,)]))
        odd = {k: res[k] for k in ("stau1", "snutau", "chi1", "cha1", "gluino", "stop1", "selR")}
        res["lsp"] = min(odd, key=odd.get)
    if keep and not bad and "MASS" in b:
        fn = os.path.join(HERE, "slha", "pt92_%s.slha" % keep); open(fn, "w").write(out)
        res["slha"] = fn
    return res


def solve(name, delta=0.0, sgn=-1, anorm=1.0, mb=MB, mtau=MTAU, tb0=58.5):
    M12 = MS_T / 1.40; tb = tb0
    for it in range(4):
        f = lambda t: (lambda r: r["hd"] if r["hd"] is not None and not r["bad"] else float("nan"))(
            run(t, M12, delta, sgn, anorm, mb, mtau, at_lambda=True))
        grid = [tb + 3 - 0.5 * k for k in range(15)]
        vals = [f(t) for t in grid]
        br = [(x, y) for x, y, fx, fy in zip(grid[1:], grid[:-1], vals[1:], vals[:-1]) if fx == fx and fy == fy and fx * fy < 0]
        if not br:
            return dict(name=name, delta=delta, sgn=sgn, anorm=anorm, error="no bracket", grid=grid, vals=vals)
        tb = brentq(f, br[0][0], br[0][1], xtol=1e-3)
        low = run(tb, M12, delta, sgn, anorm, mb, mtau)
        if "M_S" not in low:
            return dict(name=name, delta=delta, sgn=sgn, anorm=anorm, error="no spectrum", flags=low["flags"])
        M12 *= MS_T / low["M_S"]
        if abs(low["M_S"] / MS_T - 1) < 2e-3:
            break
    low = run(tb, M12, delta, sgn, anorm, mb, mtau, keep=name)
    hi = run(tb, M12, delta, sgn, anorm, mb, mtau, at_lambda=True)
    return dict(name=name, delta=delta, sgn=sgn, anorm=anorm, mb=mb, mtau=mtau, M12=M12, tanb_MZ=tb, hd_check=hi["hd"],
                g2_L=hi["g2"], **{k: v for k, v in low.items() if k not in ("tanb_in", "hd", "g2", "yb", "ytau")})


def job(a):
    try:
        return solve(a[0], **a[1])
    except Exception as e:
        return dict(name=a[0], error=repr(e))


if __name__ == "__main__":
    from multiprocessing import Pool
    J = [("base", {}), ("mb+", {"mb": MB + 0.007}), ("mb-", {"mb": MB - 0.007}),
         ("dbqcd+15", {"mb": MB / (1 + 0.15 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}),
         ("dbqcd-15", {"mb": MB / (1 - 0.15 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}),
         ("dtau0", {"mtau": MTAU * (1 + DB["Delta_tau"])}), ("dtau2", {"mtau": MTAU * (1 + DB["Delta_tau"]) / (1 + 2 * DB["Delta_tau"])}),
         ("A0.5", {"anorm": 0.5}), ("A1.5", {"anorm": 1.5}), ("A0", {"anorm": 0.0}),
         ("delta+0.05", {"delta": 0.05}), ("delta-0.05", {"delta": -0.05}), ("s+1", {"sgn": +1})]
    with Pool(8) as p:
        out = p.map(job, J)
    for o in out:   # micrOMEGAs serially
        if o.get("slha") and not o.get("bad"):
            o.update(scan88.flav(o["slha"]))
            if o["name"] in ("base", "A0.5", "A1.5", "delta+0.05", "delta-0.05"):
                o.update({"relic_" + k: v for k, v in relic(o["slha"]).items()})
        o["bsmumu_norm"] = o["bsmumu"] / 3.41289e-9 * 3.64 * 1e-9 if o.get("bsmumu") else None
        print(o["name"], o.get("error") or "tb=%.2f M12=%.0f stau1=%.0f chi1=%.0f gl=%.0f st1=%.0f mA=%.0f h=%.2f lsp=%s Bsmm=%.3g Om=%s" % (
            o["tanb_MZ"], o["M12"], o["stau1"], o["chi1"], o["gluino"], o["stop1"], o["A"], o["h"], o["lsp"],
            o["bsmumu_norm"] or 0, o.get("relic_omega_full")), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_pt92.json"), "w"), indent=1, default=float)
