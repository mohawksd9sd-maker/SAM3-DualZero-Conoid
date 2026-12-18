"""STARK Phase 4, Route B [V]: weighted-L2 (Mellin-Plancherel) norm of the model solution operator on the EXACT cone C(S3xS3).
For eta = r^lam u: d and Theta' are scale covariant, L(r^lam u) = r^(lam-1) M(lam) u, so on the exact cone the operator
T: source s -> eta = M^+ [0; -D4] s (min-norm gauge, admissible sources Z = ker T_G2 D4) acts sector-wise as T(lam) on the Mellin line
Re lam = mu, and its operator norm on r^mu-weighted L2 (and, since T is order 0 and block-diagonal in (sector, tau), on every b-Sobolev
H^k_mu with multiplier (1+|tau|^2+c)^(k/2)) equals sup over sectors and tau of ||T(mu + i tau)||.
K-family sectors (a,a,0) a = 2..AMAX (a = 0 excluded: actual sources there are closed, d S = 0, verified in nl_s3s3), and all even-sum
sectors with labels sum <= 18 (general lean builder) for the non-K problem."""
import sys, os, json, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import *
from lean import build_lean
MYDIR = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(MYDIR, "..", "..", "results")
lam1 = (-7 + np.sqrt(97)) / 2
AMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60
def nullsp(A_, tol=1e-10):
    U, s, Vh = np.linalg.svd(A_); rk = int((s > tol * max(s.max(), 1e-300)).sum()); return Vh[rk:].conj().T
def normT(ops, lam):
    D3, D4, Tp, M, Tg = ops; Mx = M(lam); D4x = D4(lam); nt = D3(lam).shape[0]
    F = np.vstack([np.zeros((nt, D4x.shape[1])), -D4x]); Z = nullsp(Tg @ D4x) if Tg.size else np.eye(D4x.shape[1])
    U, s, Vh = np.linalg.svd(Mx); nz = s > 1e-10 * s.max()
    Mp = (Vh[:len(s)][nz].conj().T / s[nz]) @ U[:, :len(s)][:, nz].conj().T
    T = Mp @ F @ Z
    return float(np.linalg.svd(T, compute_uv=False).max()) if T.size else 0.0
def prep(op):
    D3, D4, Tp, M = L.pencil(op); Tg, _ = L.T_matrix(op); return (D3, D4, Tp, M, Tg)
taus = np.concatenate([np.linspace(0, 2, 41), np.linspace(2.25, 10, 32), np.linspace(11, 40, 30)])
MUS = [1.6, 1.9726, 2.1366, 2.4, 2.7, 2 * lam1]
out = dict(MUS=MUS, AMAX=AMAX, taus=[float(t) for t in taus], K={}, general={})
t0 = time.time(); KO = {}
for a in range(2, AMAX + 1, 2):
    KO[a] = prep(build_lean(a))
for mu in MUS:
    rec = {}
    for a, o in KO.items():
        vals = [normT(o, mu + 1j * t) for t in taus] + [normT(o, mu - 1j * t) for t in taus[1:6]]
        i = int(np.argmax(vals)); rec[a] = dict(sup=float(max(vals)), at_tau=float(taus[i]) if i < len(taus) else -float(taus[1 + i - len(taus)]), at_tau0=vals[0])
    am = max(rec, key=lambda k: rec[k]["sup"])
    out["K"][str(mu)] = dict(sup_all=rec[am]["sup"], argmax_a=am, at_tau=rec[am]["at_tau"], per_a={str(k): v for k, v in rec.items()})
    print("K mu %.4f sup ||T|| = %.4f at a=%d tau=%.3f   per-a sup (a=2,4,6,10,20,40,last): %s" % (mu, rec[am]["sup"], am, rec[am]["at_tau"], [round(rec[k]["sup"], 3) for k in (2, 4, 6, 10, 20, 40, max(rec)) if k in rec]), "(%.0fs)" % (time.time() - t0), flush=True)
    json.dump(out, open(os.path.join(OUT, "mellin_routeB.json"), "w"), indent=1)
# general even-sum sectors (non-K problem), mu between lam1 and 2.520797
labs = [(a, b, c) for a in range(19) for b in range(a + 1) for c in range(b + 1) if (a + b + c) % 2 == 0 and 0 < a + b + c <= 18]
for mu in (1.9726, 2.2):
    rec = {}
    for lab in labs:
        if all(x == 0 for x in RT.homs(*lab)[:6]): continue
        o = prep(build_lean3(lab)); vals = [normT(o, mu + 1j * t) for t in taus[:73]]
        rec[str(lab)] = dict(sup=float(max(vals)), at_tau=float(taus[int(np.argmax(vals))]))
    am = max(rec, key=lambda k: rec[k]["sup"])
    out["general"][str(mu)] = dict(sup_all=rec[am]["sup"], argmax=am, at_tau=rec[am]["at_tau"], per_sector=rec)
    print("general mu %.4f sup ||T|| = %.4f at %s tau=%.3f (%d sectors) (%.0fs)" % (mu, rec[am]["sup"], am, rec[am]["at_tau"], len(rec), time.time() - t0), flush=True)
    json.dump(out, open(os.path.join(OUT, "mellin_routeB.json"), "w"), indent=1)
print("done")
