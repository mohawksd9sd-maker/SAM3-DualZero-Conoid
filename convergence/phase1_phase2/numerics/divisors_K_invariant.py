"""SAM-3 (originator: Shawn Dykes). [C] Small divisors for a K-invariant single-sector seed on C(S^3xS^3), K = diag SU(2)_{12} x SU(2)_3
(working hypothesis, to be verified: the expansion then stays in sectors (a,a,0), a even <= 2j). Casimir c = 3a(a+2).
Distance from j*lam1 to the nearest gamma-root (-7+sqrt(1+4c))/2 over reached sectors, j = 2..J."""
import json
from mpmath import mp, sqrt
mp.dps = 40
def root(c): return (-7 + sqrt(1 + 4 * c)) / 2
lam1 = root(24); J = 5000; d = {}
for j in range(2, J + 1):
    x = j * lam1; a0 = int((2 * x + 7) / sqrt(12)) - 1
    d[j] = float(min(abs(x - root(3 * a * (a + 2))) for a in range(max(0, a0 - 4 - a0 % 2), min(2 * j, a0 + 6) + 1, 2)))
jd = {j: d[j] * j for j in d}
out = dict(originator="Shawn Dykes", J=J, min_dist=min(d.values()), argmin=min(d, key=d.get), min_j_times_dist=min(jd.values()),
           argmin_j_times=min(jd, key=jd.get), worst=sorted(d.items(), key=lambda kv: kv[1])[:8])
json.dump(out, open("divisors_K_invariant.json", "w"), indent=1); print(out)
