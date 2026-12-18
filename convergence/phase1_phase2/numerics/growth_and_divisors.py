"""SAM-3 (originator: Shawn Dykes). Convergence evidence [C].
(1) Root/ratio tests on stored coefficient sizes: C(CP3) eta_k exact L2 norms (cp3_norms.json); flag-cone level-k source
    coefficient norms (published results145_stageB.json, results145_level5.json; sum in quadrature over sectors).
(2) Small divisors: distance from the level rate j*lam1 to the nearest gamma-root (-7+sqrt(1+4c))/2 over all sectors the
    level-j source can reach, j = 2..J. Superset of genuine roots (g>0 not imposed), so these distances are worst cases."""
import json, math
from mpmath import mp, mpf, sqrt
mp.dps = 40
out = dict(originator="Shawn Dykes")
# ---- (1a) CP3
d = json.load(open("cp3_norms.json"))
n = {int(k): math.sqrt(sum(v["L2"] ** 2 for v in r.values())) for k, r in d["levels"].items()}
out["cp3_eta_L2_total"] = n
out["cp3_ratio"] = {k: n[k] / n[k - 1] for k in range(2, 6)}
out["cp3_root_rel_eta1"] = {k: (n[k] / n[1]) ** (1 / (k - 1)) for k in range(2, 6)}
# ---- (1b) flag sources
F = "<work>/sam3-g2-flagcone-publish/code/flag_tip_mode/"
sb = json.load(open(F + "results145_stageB.json"))["levels"]; l5 = json.load(open(F + "results145_level5.json"))["run_L5b"]["main"]
fs = {k: math.sqrt(sum(s["coeff_norm"] ** 2 for s in sb[f"main_{k}"]["sectors"].values())) for k in (2, 3, 4)}
fs[5] = math.sqrt(sum(s["coeff_norm"] ** 2 for s in l5["sectors"].values()))
out["flag_source_coeff_norm_total"] = fs
out["flag_source_root"] = {k: fs[k] ** (1 / k) for k in fs}
out["flag_source_ratio"] = {k: fs[k] / fs[k - 1] for k in (3, 4, 5)}
# ---- (2) small divisors
def root(c): return (-7 + sqrt(1 + 4 * c)) / 2
def s3s3_cas(a, b, c): return mpf(3) / 2 * (a * (a + 2) + b * (b + 2) + c * (c + 2))
def divisors_s3s3(J, orbit=True):
    lam1 = root(24); res = {}
    cs = {}
    for a in range(0, 2 * J + 1, 2):
        for b in range(0, 2 * J + 1, 2):
            for c in (range(0, 2 * J + 1, 2) if orbit else [0]):
                if a + b + c <= 4 * J: cs.setdefault(max(a, b, c), set()).add(int(s3s3_cas(a, b, c)))
    allc = set()
    best = None
    for j in range(1, J + 1):
        for m in (2 * j - 1, 2 * j):
            allc |= cs.get(m, set())
        if j < 2: continue
        x = j * lam1
        # nearest root: c* solving root(c)=x, scan the sorted list near it
        dmin = min(abs(x - root(c)) for c in allc if abs(root(c) - x) < 3)
        res[j] = float(dmin)
    return res
def divisors_flag(J):
    lam1 = root(32); res = {}
    for j in range(2, J + 1):
        x = j * lam1
        res[j] = float(min(abs(x - root(4 * m * (m + 2))) for m in range(0, 2 * j + 1)))
    return res
J = 300
ds = divisors_s3s3(J); df = divisors_flag(2000)
def summary(dd):
    ks = sorted(dd); worst = sorted(ks, key=lambda k: dd[k])[:8]
    jd = {k: dd[k] * k for k in ks}; jd2 = {k: dd[k] * k * k for k in ks}
    return dict(min_over_j=min(dd.values()), worst_j=[(k, dd[k]) for k in worst], min_j_times_dist=min(jd.values()),
                min_j2_times_dist=min(jd2.values()), argmin_j2=min(jd2, key=jd2.get), Jmax=max(ks))
out["s3s3_orbit_seed_small_divisors"] = summary(ds); out["s3s3_orbit_seed_small_divisors_by_j"] = ds
out["flag_small_divisors"] = summary(df)
json.dump(out, open("growth_and_divisors.json", "w"), indent=1)
for k in ("cp3_eta_L2_total", "cp3_ratio", "cp3_root_rel_eta1", "flag_source_coeff_norm_total", "flag_source_root", "flag_source_ratio",
          "s3s3_orbit_seed_small_divisors", "flag_small_divisors"): print(k, out[k])
