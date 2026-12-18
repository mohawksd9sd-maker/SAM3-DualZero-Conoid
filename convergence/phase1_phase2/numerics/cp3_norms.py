"""SAM-3 (originator: Shawn Dykes). Convergence evidence [C]: sizes of the stored C(CP3) expansion coefficients eta_1..eta_5
(rate-1 (2,0) seed, polyhomogeneous ansatz eta_k = r^k sum_j (log r)^j eta_{k,j}) from the published level-5 run (doc 137f work files).
Read-only on the work files. Norms: pointwise max over random sample points of |eta_{k,j}| (35 components, orthonormal coframe),
Only the exact L2(SU(3)) norm via Schur orthogonality."""
import os, sys, json, math, pickle, time
os.environ.setdefault("WORK137E", "<work>/sam3-137e-work"); os.environ.setdefault("WORK137F", "/tmp/sam3conv-137f-dummy")
sys.path.insert(0, "<work>/sam3-137e/experiments/doc137f"); sys.path.insert(0, "<work>/sam3-137e/experiments/doc137e")
import numpy as np
import level137f as L
C = L.C; SE = L.SE
W = "<work>/sam3-137f-work"
out = dict(originator="Shawn Dykes", source_dir=W, norm='exact L2(SU(3)) via Schur orthogonality, no sampling', levels={})
smp = None
for k in range(1, 6):
    ls = L.load_ls(os.path.join(W, f"main_eta{k}.pkl"))
    rec = {}
    for j, sec in sorted(ls.parts.items()):
        if not sec.terms: continue
        l2 = 0.0
        for irr, Am, c in sec.terms:
            y = irr["inv"] @ c
            l2 += C.section_norm([(Am, y)], irr["V"]["dim"]) ** 2
        rec[str(j)] = dict(L2=math.sqrt(l2),
                           sectors=[list(irr["pq"]) for irr, _, _ in sec.terms])
    out["levels"][str(k)] = rec
    print(k, json.dumps({j: r["L2"] for j, r in rec.items()}), flush=True)
json.dump(out, open("cp3_norms.json", "w"), indent=1)
