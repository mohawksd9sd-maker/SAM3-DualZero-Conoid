"""Doc 90 part 1, method B: impose the spectral H_d condition 11 y_b^2 + y_tau^2 = (20/3) g_2^2 at Lambda directly inside
SOFTSUSY 4.1.13 (its own full one-loop m_b, m_tau corrections with exact sparticle masses, resummed Delta_b), reading
the running couplings at Q = Lambda via SLHA MODSEL 12.  Solves for tan(beta)(M_Z), reports tan(beta)(M_SUSY), m_A,
Bs->mumu (micrOMEGAs flav88).  Framework / questions: Shawn Dykes."""
import json, math, os, re, subprocess, sys
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc76")); sys.path.insert(0, os.path.join(EXP, "doc88"))
from softsusy_2loop import TEMPLATE, parse_slha, SOFTPOINT   # noqa: E402
import scan88                                                # noqa: E402  (flav driver)
D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
R75 = {}
for f in ("results_route2.json", "results_route2_batch2.json"):
    for o in json.load(open(os.path.join(EXP, "higgs_routes_75", f))):
        if o["ok"] and not o["b"].get("mode") and not o["b"].get("alpha_s"):
            R75[(o["b"]["m0"], o["b"]["A0"])] = o["info"]["MS_over_M12"]
PT = {"r2_0.5_0": (0.5, 0.0), "r2_0.75_-0.2": (0.75, -0.2), "b2_0.3_-0.6": (0.3, -0.6), "b2_0.8_-0.6": (0.8, -0.6), "b2_0_0": (0.0, 0.0)}
MT, AS, MB = 172.60, 0.1180, 4.183      # PDG 2026 [I]
os.makedirs(os.path.join(HERE, "slha"), exist_ok=True)


def run(tag, tanb, M12, mb=MB, alpha_s=AS, mt=MT, keep=False, at_lambda=True, mtau=1.77686):
    m0, A0 = PT[tag]
    Lam = D83[tag]["Lambda"]
    inp = TEMPLATE.format(alpha_s=alpha_s, mt=mt, m0=m0 * M12, m12=M12, tanb=tanb, A0=A0 * M12, Lam=Lam)
    inp = inp.replace("    5   4.180000000e+00", "    5   %.6e" % mb).replace("    7   1.776860000e+00", "    7   %.6e" % mtau)
    if at_lambda:
        inp = inp.replace("Block MODSEL\n    1    1\n", "Block MODSEL\n    1    1\n   12   %.6e\n" % Lam)
    p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, timeout=600)
    out = p.stdout
    spi = out.split("Block SPINFO")[1].split("Block")[0] if "Block SPINFO" in out else ""
    bad = any(re.match(r"^\s+4\s", l) for l in spi.splitlines())
    blocks = re.split(r"\n(?=Block )", out)
    def blk(name):
        for b in blocks:
            if b.startswith("Block " + name + " ") or b.startswith("Block " + name + "\n"):
                return b
        return ""
    def val(b, key):
        for l in b.splitlines()[1:]:
            t = l.split("#")[0].split()
            if len(t) >= len(key) + 1 and all(int(t[i]) == key[i] for i in range(len(key))):
                return float(t[len(key)])
        return None
    gb, yd, ye, hm = blk("gauge"), blk("yd"), blk("ye"), blk("hmix")
    qs = [float(x) for x in re.findall(r"Q=\s*([0-9.eE+-]+)", gb)]
    g2, yb, ytau = val(gb, (2,)), val(yd, (3, 3)), val(ye, (3, 3))
    b = parse_slha(out)
    res = dict(tag=tag, tanb_in=tanb, Q_out=qs[0] if qs else None, g2=g2, yb=yb, ytau=ytau, bad=bad,
               hd=(11 * yb * yb + ytau * ytau - 20 / 3 * g2 * g2) if None not in (g2, yb, ytau) else None)
    if "MASS" in b:
        res["mA"] = abs(b["MASS"].get((36,), float("nan")))
        res["tanb_Q"] = b.get("HMIX", {}).get((2,))
        ms = b.get("MSOFT", {})
        if (43,) in ms and (46,) in ms:
            res["M_S"] = math.sqrt(abs(ms[(43,)] * ms[(46,)]))
        res["stau1"] = abs(b["MASS"].get((1000015,), float("nan")))
        res["chi1"] = abs(b["MASS"].get((1000022,), float("nan")))
        res["gluino"] = abs(b["MASS"].get((1000021,), float("nan")))
        res["stop1"] = abs(b["MASS"].get((1000006,), float("nan")))
        res["h"] = abs(b["MASS"].get((25,), float("nan")))
    if keep and not bad:
        fn = os.path.join(HERE, "slha", "hd_%s_%.3f.slha" % (tag, tanb)); open(fn, "w").write(out)
        res.update(scan88.flav(fn))
    return res


def solve(tag, mb=MB, alpha_s=AS, mt=MT, M12=None, mtau=1.77686):
    """M12 such that SOFTSUSY M_S = doc 83 M_S; tan(beta)(M_Z) such that the H_d condition holds at Lambda."""
    M12 = M12 or D83[tag]["M_S_phys"] / 1.40
    tb = D83[tag]["tanb"]
    for it in range(3):
        f = lambda t: (lambda r: r["hd"] if r["hd"] is not None and not r["bad"] else float("nan"))(run(tag, t, M12, mb, alpha_s, mt, mtau=mtau))
        grid = [tb + 2 - 0.5 * k for k in range(25)]
        vals = [f(t) for t in grid]
        br = [(a, b) for a, b, fa, fb in zip(grid[1:], grid[:-1], vals[1:], vals[:-1]) if fa == fa and fb == fb and fa * fb < 0]
        tb = brentq(f, br[0][0], br[0][1], xtol=1e-3)
        low = run(tag, tb, M12, mb, alpha_s, mt, at_lambda=False, mtau=mtau)
        M12 *= D83[tag]["M_S_phys"] / low["M_S"]
        if abs(low["M_S"] / D83[tag]["M_S_phys"] - 1) < 2e-3:
            break
    low = run(tag, tb, M12, mb, alpha_s, mt, keep=False, at_lambda=False, mtau=mtau)
    hi = run(tag, tb, M12, mb, alpha_s, mt, mtau=mtau)
    return dict(tag=tag, mb=mb, alpha_s=alpha_s, mt=mt, mtau=mtau, M12=M12, tanb_MZ=tb, tanb_MSUSY=low["tanb_Q"], tanb_Lambda=hi["tanb_Q"],
                M_S=low["M_S"], mA=low["mA"], stau1=low["stau1"], hd_check=hi["hd"], yb_L=hi["yb"], ytau_L=hi["ytau"], g2_L=hi["g2"],
                tanb_chain=D83[tag]["tanb"], **{k: low.get(k) for k in ("bsg", "bsmumu", "damu")})


def job(a):
    tag, name, kw = a
    try:
        return dict(name=name, **solve(tag, **kw))
    except Exception as e:
        return dict(name=name, tag=tag, error=repr(e))


if __name__ == "__main__":
    from multiprocessing import Pool
    V = {"base": {}, "mb+": {"mb": MB + 0.007}, "mb-": {"mb": MB - 0.007}, "as+": {"alpha_s": 0.1189}, "as-": {"alpha_s": 0.1171},
         "mt_chain": {"mt": None}}
    # threshold-uncertainty variants mapped onto equivalent m_b / m_tau input shifts (y_b ~ m_b/(1+Delta_b), y_tau ~ m_tau/(1+Delta_tau)),
    # sizes from the doc 83 chain values at each point (results_db90.json): gluino Delta_b +-15 % [C], Delta_tau x(0..2) [C]
    DB = {o["tag"]: o["res"] for o in json.load(open(os.path.join(HERE, "results_db90.json"))) if o["name"] == "base"}
    jobs = []
    for t in PT:
        d = DB[t]
        V2 = dict(V)
        V2["dbqcd+15"] = {"mb": MB / (1 + 0.15 * d["Db_qcd"] / (1 + d["Delta_b"]))}
        V2["dbqcd-15"] = {"mb": MB / (1 - 0.15 * d["Db_qcd"] / (1 + d["Delta_b"]))}
        V2["dtau0"] = {"mtau": 1.77686 * (1 + d["Delta_tau"])}
        V2["dtau2"] = {"mtau": 1.77686 * (1 + d["Delta_tau"]) / (1 + 2 * d["Delta_tau"])}
        for n, kw in V2.items():
            kw = dict(kw)
            if n == "mt_chain":
                kw["mt"] = D83[t]["Mt"]
            jobs.append((t, n, kw))
    with Pool(8) as p:
        out = p.map(job, jobs)
    for o in out:      # micrOMEGAs serially (its scratch files are not process-safe)
        if "error" not in o:
            r = run(o["tag"], o["tanb_MZ"], o["M12"], o["mb"], o["alpha_s"], o["mt"], keep=True, at_lambda=False, mtau=o["mtau"])
            o.update({k: r.get(k) for k in ("bsg", "bsmumu", "damu")})
    for o in out:
        print(o.get("tag"), o["name"], "error" in o and o["error"] or "tanb(MS)=%.2f chain=%.2f mA=%.0f BsMuMu(norm)=%.3f stau1=%.0f" % (
            o["tanb_MSUSY"], o["tanb_chain"], o["mA"], o["bsmumu"] / 3.41289e-9 * 3.64, o["stau1"]), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_sshd90.json"), "w"), indent=1, default=float)
