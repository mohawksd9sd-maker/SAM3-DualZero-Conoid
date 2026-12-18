import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nl_s3s3 as Q
np = Q.np; C = Q.C; S2 = Q.S2
e1, fo = Q.seed(); e2, i2 = Q.level(2, [e1])
for N, etas in ((2, [e1]), (3, [e1, e2])):
    cands = [Q.sector(a)["irr"] for a in range(0, 2 * N + 1, 2)]
    for a in range(0, 2 * N + 1, 2): Q.ops_for(a)
    smp = C.Sampler(C.sample_points_s3(80, 99 + N)); vals = [e.values(smp) for e in etas]
    F = np.array([Q.series_fast([Q.PHI0] + [v[s] for v in vals], N)[N] for s in range(80)])
    fitc, fres, cond = C.fit(F, smp, cands, Q.OPS)
    for a in range(0, 2 * N + 1, 2):
        cc = fitc[(a, a, 0)][0]; s = np.concatenate([cc[3], cc[4]]); bf, d = Q.OPS[(a, a, 0)]
        D4 = S2.d_cone(d, 4, N * Q.lam1, len(bf[3]), len(bf[4]))
        print("N", N, "a", a, "|s|=%.3e" % np.linalg.norm(s), "|D4 s|=%.3e" % np.linalg.norm(D4 @ s), "|D4|=%.2f" % np.linalg.norm(D4, 2))
