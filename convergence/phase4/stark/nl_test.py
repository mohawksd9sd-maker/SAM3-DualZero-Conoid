"""Phase 4 diagnostic: is the level-3 trivial-sector (a=0) residual gauge dependent? Re-solve level 2 adding random kernel
(gauge) elements of M(2 lam1) in sectors a=2,4, then redo level 3 and print the a=0 residual. Also: random-sample re-fit."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nl_s3s3 as Q
np = Q.np; C = Q.C; S2 = Q.S2; A = Q.A
e1, fo = Q.seed()
e2, info2 = Q.level(2, [e1])
_, info3 = Q.level(3, [e1, e2]); print("min-norm gauge: a0 residual", info3["sectors"]["0"].get("residual_lstsq"), "src", info3["sectors"]["0"]["src_coef_norm"])
_, info3b = Q.level(3, [e1, e2], seedv=5); print("other samples: a0 residual", info3b["sectors"]["0"].get("residual_lstsq"), "src", info3b["sectors"]["0"]["src_coef_norm"])
rng = np.random.default_rng(11)
for trial in range(3):
    terms = []
    for irr, Am, c in e2.terms:
        a = irr["pq"][0]; s = Q.SECT[a]; bf = s["bf"]; d = s["d"]
        n2, n3, n4 = len(bf[2]), len(bf[3]), len(bf[4])
        M = np.vstack([S2.d_cone(d, 3, 2 * Q.lam1, n2, n3), S2.d_cone(d, 4, 2 * Q.lam1, n3, n4) @ C.theta_prime_hom(bf, Q.D1x)])
        K = Q.nullsp(M)
        if K.shape[1]:
            xk = K @ (rng.normal(size=K.shape[1]) + 1j * rng.normal(size=K.shape[1]))
            Am = Am + A.emb(2, True) @ S2.to_hom(bf[2], xk[:n2]) + A.emb(3, False) @ S2.to_hom(bf[3], xk[n2:])
        terms.append((irr, Am, c))
    e2g = C.Section(terms)
    _, i3 = Q.level(3, [e1, e2g]); print("gauge trial", trial, "a0 residual", i3["sectors"]["0"].get("residual_lstsq"), "src", i3["sectors"]["0"]["src_coef_norm"], "a4 res", i3["sectors"]["4"].get("residual_lstsq"))
# scaled seed: if the obstruction is genuine it scales like t^3 (coefficient fixed); also check level-3 with eta2 = 0
_, i3z = Q.level(3, [e1, C.Section([])]); print("eta2=0: a0 residual", i3z["sectors"]["0"].get("residual_lstsq"), "src", i3z["sectors"]["0"]["src_coef_norm"])
