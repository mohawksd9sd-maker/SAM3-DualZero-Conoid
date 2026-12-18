**What the recursion shows.**

1. **Suppression of near-resonant spikes [V].** The model operator T_N = M(N lam1)^+ [0; -D4] has norm about 1.5 N lam1 / dist (Phase 3), which spikes at near-resonant N. On the actual sources, the projection onto the worst singular direction is small, so the spikes are suppressed. Near-resonant levels:

| N | sector | dist | worst-case ||T_N|| | actual gain | suppression factor ||T_N||/gain | share on y* |
|---|---|---|---|---|---|---|
| 6 | a=6 | 0.0362 | 332.35 | 0.493 | 674 | 0.023 |
| 11 | a=10 | 0.1885 | 101.18 | 0.245 | 413 | 0.075 |
| 13 | a=12 | 0.4379 | 50.77 | 0.175 | 290 | 0.252 |
| 16 | a=14 | 0.3631 | 71.90 | 0.139 | 517 | 0.363 |
| 18 | a=16 | 0.2584 | 113.25 | 0.100 | 1133 | 0.147 |
| 23 | a=20 | 0.0734 | 494.62 | 0.053 | 9332 | 0.008 |

   Over all sectors and all N >= 4, max actual gain = 1.31 (N = 22, a = 32, a sector carrying negligible mass). The suppression factor does not decay with N: it is 674 at N = 6 and 9332 at N = 23. At N = 2 and N = 3 the a = 2 gains are 3.466 and 1.646. **Cancellation does suppress the worst-case ~j^2-type spikes on every level computed.** This is a numerical statement for N <= 23 only. There is no proof that it persists.

2. **Admissibility / Lemma B on actual sources [V].** In every sector a >= 2, the source D4 S_N lies in the admissible subspace Z up to residual <= 5.8e-8 for N <= 19 (<= 2e-12 for N <= 8). For N = 20..23 the source-mass-weighted admissibility residual is 7.2e-8, 1.6e-7, 1.2e-6 and 2.6e-6. Unweighted values near 1 occur only in top sectors with relative mass < 5e-9. The trivial sector a = 0 is closed to round-off: |D4 S_N| relative <= 4.9e-14 for N <= 19, then 9.9e-12, 5.7e-11, 2.7e-11 and 4.1e-9 for N = 20..23 (accumulated round-off). So eta_N = 0 there. For N >= 21 the value exceeded the 1e-11 cutoff, and the solver reports a meaningless relative residual (~0.65) for this pure-noise right-hand side. This is the same artifact diagnosed in N = 3 before the patch.

3. **Accuracy [V].**
   - Fit residual <= 1.1e-13 at every level.
   - The per-sector least-squares residual is large only in the highest sectors (a ~ 2N). Those sectors carry less than 1e-6 of the source mass, and their error comes from the lean basis truncation at |weight| <= 8.
   - Weighted by source mass, the worst residual (excluding the a = 0 noise case) is <= 3.0e-10 through N = 19 and 3.0e-8 at N = 20. Accuracy degrades slowly with N, so levels beyond about 25 would need a larger lean basis. The log line "maxres" (up to 0.42) is that unweighted relative number in negligible sectors.

4. **Growth [V, inconclusive].**
   - ||eta_N||^(1/N) rises from 1.0555 (N=2) to 1.5216 (N=23).
   - The consecutive ratios rise and are still increasing, but by shrinking steps after N = 16.
   - Ratios N = 18..23: 1.7120, 1.7223, 1.7320, 1.7411, 1.7499, 1.7581.
   - Fits over N = 16..23:
     - R + c/N gives R = 1.916 (rss 5.1e-6).
     - a + bN gives b = 0.0099 (rss 2.0e-5).
     - a + b ln N gives 1.157 + 0.192 ln N (rss 1.4e-6).
   - Under the convergent model, the radius in t would be about 1/1.92 = 0.52 (with ||eta1|| = 1). The log model would mean radius 0.
   - Honest reading: undecided.
   - Scaling note [P]: on the exact cone the series is a power series in t r^(lam1). A radius R > 0 in t gives a torsion-free G2 structure on r < (R/t)^(1/lam1), which is a neighbourhood of the tip for every t.