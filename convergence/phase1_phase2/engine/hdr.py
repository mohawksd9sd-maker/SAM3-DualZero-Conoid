"""SAM-3 (originator: Shawn Dykes). Shared set-up: the released S3xS3 pencil engine (copied read-only from the release, checks/ and vendor/)."""
import sys, os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "4")
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); V = os.path.join(HERE, "vendor")
for sub in ("lib", "cp3_order4", "cp3_order3", "cp3_order2", "cp3_mode_scan", "all_orders", "flag_tip_mode"): sys.path.insert(0, os.path.join(V, sub))
sys.path.insert(0, os.path.join(HERE, "checks"))
import s3s3_165 as S
FL = S.FL
G = S.Geo(1.0 / 3.0); FL.G = G; FL.E = G.ext
J, OM, REO, IMO = S.nk_structure_for(G, G.ext, -1)
import core137e as C
import alllevels146 as L
A = C.A; S2 = C.S2
PHI0 = A.emb(3, False) @ REO - A.emb(2, True) @ OM
S2.PHI0 = PHI0; C.PHI0 = PHI0; S2._cache.clear()
f0, D1, Hh, errs = S2.theta_derivs(); L._D1 = D1
def build(lab):
    Vr, cas = S.irrep(*lab, G)
    b = {k: FL.homH_kron(Vr, k) for k in range(6)}; d = {k: FL.dmat(Vr, k, b[k], b[k + 1]) for k in range(5)}
    return dict(pq=lab, b=b, d=d, cas=cas, dim=Vr["dim"], swap=None, V=Vr)
