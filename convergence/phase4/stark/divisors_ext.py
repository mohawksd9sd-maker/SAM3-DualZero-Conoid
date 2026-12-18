"""STARK: extended small-divisor numerics (Phase 1 F3 / Route-A divisor bound), float64 vectorised, worst cases re-checked in mpmath.
(1) K-invariant seed on C(S3xS3): roots (-7+sqrt(1+12a(a+2)))/2, a even <= 2j, rate j*lam1, lam1=(-7+sqrt97)/2. Phase 1 went to j=5000.
(2) Flag cone, sectors (m,m): roots (-7+sqrt(1+16m(m+2)))/2, m <= 2j, lam1 = root(m=2). Phase 1 went to j=2000.
(3) S3xS3 S3-orbit seed: Casimir c = 12 n (n = sum of three triangular numbers p(p+1)/2 with p,q,r <= j, p+q+r <= 2j); Phase 1 went to j=300.
    Every n near the target is a sum of 3 triangular numbers (Gauss); representability under the level constraint is checked explicitly
    for the nearest n of each j (exact integer search)."""
import json, math, sys, time
import numpy as np
from mpmath import mp, mpf, sqrt as msqrt
mp.dps = 50
HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__)); OUT = __import__("os").path.join(HERE, "..", "..", "results")
JK = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
JF = int(sys.argv[2]) if len(sys.argv) > 2 else 10_000_000
JO = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
lam1 = (-7 + math.sqrt(97)) / 2
def scan_family(J, coef, lam, mmax_of_j, chunk=2_000_000):
    # roots r(m) = (-7+sqrt(1+coef*m(m+2)))/2 over m in allowed set; nearest m to x via inverse, check neighbours
    best = dict(min_dist=1e9); recs_j = []; jd_min = (1e9, 0); j2d_min = (1e9, 0); dmin = (1e9, 0)
    worst = []
    for s0 in range(2, J + 1, chunk):
        j = np.arange(s0, min(J, s0 + chunk - 1) + 1, dtype=np.float64)
        x = j * lam; tgt = ((2 * x + 7) ** 2 - 1) / coef  # m(m+2)
        m0 = np.floor(-1 + np.sqrt(1 + tgt))
        d = np.full(len(j), np.inf)
        for dm in (-2, -1, 0, 1, 2):
            m = m0 + dm
            ok = (m >= 0) & (m <= mmax_of_j(j)) & (np.mod(m, 2) == 0 if coef == 12 else True)
            r = (-7 + np.sqrt(1 + coef * m * (m + 2))) / 2
            d = np.where(ok, np.minimum(d, np.abs(x - r)), d)
        if coef == 12:  # a even: neighbours by step 2 might be needed
            for dm in (-3, 3, -4, 4):
                m = m0 + dm; ok = (m >= 0) & (m <= mmax_of_j(j)) & (np.mod(m, 2) == 0)
                r = (-7 + np.sqrt(1 + coef * m * (m + 2))) / 2; d = np.where(ok, np.minimum(d, np.abs(x - r)), d)
        i = int(np.argmin(d)); dmin = min(dmin, (float(d[i]), int(j[i])))
        jd = d * j; i = int(np.argmin(jd)); jd_min = min(jd_min, (float(jd[i]), int(j[i])))
        j2 = d * j * j; i = int(np.argmin(j2)); j2d_min = min(j2d_min, (float(j2[i]), int(j[i])))
        idx = np.argsort(jd)[:12]; worst += [(float(jd[k]), int(j[k]), float(d[k])) for k in idx]
    worst.sort(); worst = worst[:12]
    return dict(J=J, min_dist=dmin, min_j_times_dist=jd_min, min_j2_times_dist=j2d_min, worst_by_j_times_dist=worst)
def mp_check(coef, lamexpr, j, mmax):
    x = j * lamexpr; best = None
    tgt = ((2 * x + 7) ** 2 - 1) / coef; m0 = int(mp.floor(-1 + msqrt(1 + tgt)))
    for m in range(max(0, m0 - 4), m0 + 5):
        if m > mmax or (coef == 12 and m % 2): continue
        dd = abs(x - (-7 + msqrt(1 + coef * m * (m + 2))) / 2); best = dd if best is None or dd < best else best
    return float(best)
out = dict(note=__doc__)
t = time.time()
lamK = (-7 + msqrt(97)) / 2
K = scan_family(JK, 12, lam1, lambda j: 2 * j); K["mp_recheck"] = [(jj, dd, mp_check(12, lamK, jj, 2 * jj)) for _, jj, dd in K["worst_by_j_times_dist"][:6]]
K["secs"] = time.time() - t; out["K_invariant_s3s3"] = K; print("K", json.dumps(K)[:900], flush=True)
t = time.time(); lamF = (-7 + math.sqrt(1 + 16 * 8)) / 2; lamFm = (-7 + msqrt(129)) / 2
F = scan_family(JF, 16, lamF, lambda j: 2 * j); F["mp_recheck"] = [(jj, dd, mp_check(16, lamFm, jj, 2 * jj)) for _, jj, dd in F["worst_by_j_times_dist"][:6]]
F["secs"] = time.time() - t; out["flag_mm"] = F; print("F", json.dumps(F)[:900], flush=True)
# running minima at decades, for an exponent estimate
def decades(coef, lam, J):
    res = {}; cur = 1e9; j = np.arange(2, J + 1, dtype=np.float64); x = j * lam
    tgt = ((2 * x + 7) ** 2 - 1) / coef; m0 = np.floor(-1 + np.sqrt(1 + tgt)); d = np.full(len(j), np.inf)
    for dm in range(-4, 5):
        m = m0 + dm; ok = (m >= 0) & ((np.mod(m, 2) == 0) if coef == 12 else True)
        d = np.where(ok, np.minimum(d, np.abs(x - (-7 + np.sqrt(1 + coef * m * (m + 2))) / 2)), d)
    rm = np.minimum.accumulate(d); out_ = {}
    for e in range(1, int(math.log10(J)) + 1):
        k = 10 ** e - 2
        if k < len(rm): out_[10 ** e] = float(rm[k])
    return out_
out["K_running_min_dist_at_J"] = decades(12, lam1, min(JK, 10_000_000)); out["flag_running_min_dist_at_J"] = decades(16, lamF, min(JF, 10_000_000))
for nm in ("K_running_min_dist_at_J", "flag_running_min_dist_at_J"):
    ks = sorted(out[nm]); xs = np.log([float(k) for k in ks[1:]]); ys = np.log([out[nm][k] for k in ks[1:]])
    out[nm + "_loglog_slope"] = float(np.polyfit(xs, ys, 1)[0]); print(nm, out[nm], out[nm + "_loglog_slope"], flush=True)
# (3) orbit seed: nearest c = 12 n, n integer
t = time.time()
def tri_rep(n, j):
    T = [p * (p + 1) // 2 for p in range(j + 1)]; Ts = set(T); ix = {v: p for p, v in enumerate(T)}
    for p in range(j + 1):
        if T[p] > n: break
        for q in range(p, j + 1):
            rem = n - T[p] - T[q]
            if rem < 0: break
            if rem in Ts and rem >= T[q]:
                r = ix[rem]
                if r <= j and p + q + r <= 2 * j: return (p, q, r)
    return None
orb = {}; worst = []
j = np.arange(2, JO + 1, dtype=np.float64); x = j * lam1; n0 = np.floor(((2 * x + 7) ** 2 - 1) / 48)
d = np.minimum(np.abs(x - (-7 + np.sqrt(1 + 48 * n0)) / 2), np.abs(x - (-7 + np.sqrt(1 + 48 * (n0 + 1))) / 2))
nbest = np.where(np.abs(x - (-7 + np.sqrt(1 + 48 * n0)) / 2) <= np.abs(x - (-7 + np.sqrt(1 + 48 * (n0 + 1))) / 2), n0, n0 + 1)
j2 = d * j * j; jd = d * j
order = np.argsort(j2)[:15]; reps = []
for k in order:
    jj = int(j[k]); nn = int(nbest[k]); rp = tri_rep(nn, jj); reps.append(dict(j=jj, n=nn, c=12 * nn, dist=float(d[k]), j2_dist=float(j2[k]), rep_pqr=rp))
o300 = d[: 299]
out["s3s3_orbit_seed"] = dict(J=JO, min_dist=(float(d.min()), int(j[np.argmin(d)])), min_j_times_dist=(float(jd.min()), int(j[np.argmin(jd)])),
                              min_j2_times_dist=(float(j2.min()), int(j[np.argmin(j2)])), worst15_by_j2dist_with_representation=reps,
                              check_vs_phase1_J300=dict(min_dist=(float(o300.min()), int(j[np.argmin(o300)])), min_j2_dist=float((o300 * j[:299] ** 2).min())),
                              secs=time.time() - t)
print("orbit", json.dumps(out["s3s3_orbit_seed"])[:1500], flush=True)
json.dump(out, open(__import__("os").path.join(OUT, "divisors_extended.json"), "w"), indent=1, default=str); print("done")
