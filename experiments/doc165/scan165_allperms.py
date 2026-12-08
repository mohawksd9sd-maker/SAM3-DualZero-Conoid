"""Doc 165: mode scan on the G2 cone over nearly-Kahler S^3xS^3 (rates in (-3,4]); reuses doc 145 stageA analyse. Originator: Shawn Dykes."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import s3s3_165 as S
FL = S.FL
c = 1.0 / 3.0
G = S.Geo(c); FL.G = G; FL.E = G.ext; FL.nk_structure = lambda sign=1: S.nk_structure_for(G, G.ext, sign); FL.homH = FL.homH_kron
chk = S.nk_checks(G, G.ext)
sys.path.insert(0, os.path.join(HERE, "..", "doc145"))
import stageA145 as A
t, pmin, check = A.weitzenbock()
print("nk checks", chk); print("weitzenbock t, pmin", t, pmin, flush=True)
CMAX = A.cas_threshold(A.lam_from_mu(0) * 0 + (A.LAM_MAX + 3) * (A.LAM_MAX + 4), t, pmin)
print("Cas threshold for rate<=4:", CMAX, flush=True)
labs = []
for a in range(0, 12):
    for b in range(0, 12):
        for cc in range(0, 12):
            if (a + b + cc) % 2: continue
            cas = 1.5 * (a * (a + 2) + b * (b + 2) + cc * (cc + 2))
            if cas <= CMAX + 1e-9: labs.append((a, b, cc, cas))
labs.sort(key=lambda x: (x[3], x[:3])); print(len(labs), "irreps (all ordered triples, even sum)", flush=True)
out = {"c": c, "nk": chk, "t": t, "pmin": pmin, "cas_threshold": CMAX, "irreps": {}}
t0 = time.time()
for (a, b, cc, cas) in labs:
    V, casn = S.irrep(a, b, cc, G)
    assert abs(casn - cas) < 1e-2, (a, b, cc, casn, cas)
    r = A.analyse(V)
    wb = check(V, casn) if V["dim"] <= 60 else None
    keep = {str(round(l, 6)): dict(S_eig=v["S_eig"], S_sys=v["S_sys"], gauge_w1=v["gauge_w1"], gauge_w2=v["gauge_w2"], gen_w1=v["genuine_w1"], gen_w2=v["genuine_w2"]) for l, v in r["rates"].items()}
    out["irreps"][f"{a},{b},{cc}"] = dict(dim=V["dim"], cas=casn, homT=r["homT_dims"], d2=r["d2"], lap0=r["lap0"][:3], rates=keep, weitz_err=wb)
    gen = {k: v for k, v in keep.items() if v["gen_w1"] or v["gen_w2"]}
    print(f"({a},{b},{cc}) dim {V['dim']} cas {casn:.2f} homT {r['homT_dims']} d2 {r['d2']:.1e} weitz {wb} genuine {gen}  [{time.time()-t0:.0f}s]", flush=True)
    json.dump(out, open(os.path.join(HERE, "results165_allperms.json"), "w"), indent=1)
