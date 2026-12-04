"""Doc 88: continuous scan of the (m0/M12, A0/M12) boundary plane with SOFTSUSY 4.1.13 (two-loop soft running,
two-loop EWSB tadpoles, Block SOFTSUSY 7 = 2) at the doc 83 scale of the (0.5, 0) point (M12 = M_S/1.4009,
tan beta = 60.49, Lambda = 7.43e15 GeV), PDG 2026 inputs M_t = 172.60, alpha_s = 0.1180 [I].
Per point: validity, LSP, spectrum, Delta_EW, and micrOMEGAs 6.2.4 flavour/g-2
(flav88.c).  SLHA files go to slha/ (regenerated, not committed).  Framework/questions: Shawn Dykes."""
import json, math, os, re, subprocess, sys
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
from softsusy_2loop import TEMPLATE, parse_slha, SOFTPOINT   # noqa: E402
MO = "/workspace/tools/micromegas/micromegas_6.2.4/MSSM"
D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(HERE, "..", "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
R05 = D83["r2_0.5_0"]
M12 = R05["M_S_phys"] / 1.4008691404056337
TANB, LAM = R05["tanb"], R05["Lambda"]
MT, AS = 172.60, 0.1180        # PDG 2026 [I]
MZ = 91.1876
NAMES = {1000015: "stau1", 2000015: "stau2", 1000016: "snutau", 1000022: "chi1", 1000023: "chi2", 1000024: "cha1",
         1000021: "gluino", 1000006: "stop1", 2000006: "stop2", 36: "A", 37: "Hpm", 25: "h", 1000011: "selL", 2000011: "selR"}


def flav(fn):
    p = subprocess.run(["./flav88", fn], cwd=MO, capture_output=True, text=True, timeout=600)
    g = lambda k: (lambda m: float(m.group(1)) if m else None)(re.search(r"^" + k + r" (\S+)", p.stdout, re.M))
    return dict(bsg=g("BSG"), bsg_sm=g("SMBSG"), bsmumu=g("BSMUMU"), damu=g("GMUON"), drho=g("DRHO"), btaunu=g("BTAUNU"))


def point(a):
    m0, A0 = a
    inp = TEMPLATE.format(alpha_s=AS, mt=MT, m0=m0 * M12, m12=M12, tanb=TANB, A0=A0 * M12, Lam=LAM)
    env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
    try:
        p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=600)
    except subprocess.TimeoutExpired:
        return dict(m0=m0, A0=A0, valid=False, flags=["timeout"])
    spi = p.stdout.split("Block SPINFO")[1].split("Block")[0] if "Block SPINFO" in p.stdout else ""
    flags = [l.split("#")[0].strip()[1:].strip() for l in spi.splitlines() if re.match(r"^\s+[34]\s", l)]
    invalid = any(re.match(r"^\s+4\s", l) for l in spi.splitlines())
    b = parse_slha(p.stdout)
    row = dict(m0=m0, A0=A0, flags=flags)
    if "MASS" not in b or "MSOFT" not in b:
        row["valid"] = False
        return row
    fn = os.path.join(HERE, "slha", "p_%.3f_%+.3f.slha" % (m0, A0)); open(fn, "w").write(p.stdout)
    m = b["MASS"]; ms, hm = b["MSOFT"], b["HMIX"]
    row.update({v: abs(m.get((k,), float("nan"))) for k, v in NAMES.items()})
    nm = b.get("NMIX", {})
    row["bino_frac"] = nm.get((1, 1), float("nan")) ** 2
    odd = {k: row[k] for k in ("stau1", "snutau", "chi1", "cha1", "gluino", "stop1", "selR")}
    row["lsp"] = min(odd, key=odd.get)
    MS = math.sqrt(ms[(43,)] * ms[(46,)]); row["MS"] = MS
    row["mu"] = hm[(1,)]; row["Xt_hat"] = (b["AU"][(3, 3)] - hm[(1,)] / TANB) / MS
    t2 = TANB ** 2
    terms = [ms[(21,)] / (t2 - 1), -ms[(22,)] * t2 / (t2 - 1), -hm[(1,)] ** 2]
    row["Delta_EW"] = max(abs(x) for x in terms) / (MZ ** 2 / 2)
    row["valid"] = bool((not invalid) and np.isfinite(row["stau1"]))
    if row["valid"]:
        row.update(flav(fn))
    return row


def grid(m0s, A0s):
    return [(round(float(m), 3), round(float(a), 3)) for m in m0s for a in A0s]


if __name__ == "__main__":
    tag = sys.argv[1] if len(sys.argv) > 1 else "coarse"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    G = grid(np.arange(0, 1.21, 0.1), np.arange(-1.2, 1.01, 0.2)) if tag == "coarse" else json.load(open(os.path.join(HERE, "grid_%s.json" % tag)))
    out = []
    with Pool(nproc) as p:
        for r in p.imap_unordered(point, G):
            out.append(r)
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in ("m0", "A0", "valid", "lsp", "stau1", "chi1", "A", "h", "bsg", "bsmumu", "damu", "Delta_EW", "flags")}), flush=True)
    json.dump(dict(M12=M12, tanb=TANB, Lambda=LAM, mt=MT, alpha_s=AS, rows=sorted(out, key=lambda r: (r["m0"], r["A0"]))),
              open(os.path.join(HERE, "results_scan88_%s.json" % tag), "w"), indent=1, default=float)
