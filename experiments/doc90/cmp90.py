"""Doc 90: chain (doc 83) vs SOFTSUSY couplings at Lambda and at M_S at the H_d solution -- locates the tan(beta) gap."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import db90                                   # noqa: E402
U, T, C, R2, smdr82 = db90.U, db90.T, db90.C, db90.R2, db90.smdr82
ss = sys.modules[T.__name__].ss if hasattr(sys.modules[T.__name__], "ss") else None


def chain_state(tag, tanb=None):
    G = smdr82.Grid("base"); G.install(U._th)
    C.set_matching = lambda mode="doc60": None; R2.set_matching = C.set_matching
    T.thresholds72 = U.thresholds83
    r83 = db90.D83[tag]; G.Mh_guess = r83["Mh"]
    sp = T.Spec(**db90.R77[tag]["v4_ewsb2"]["spec"])
    tb = tanb or r83["tanb"]
    low, hi, sm, thr = T.run_up72(r83["Mt"], tb, r83["M_S"], sp, 0.1180, True, sm3=True, mssm3=True)
    tL = math.log(r83["Lambda"])
    g1, g2, g3, yt, yb, ytau, _ = hi.sol(tL)
    g1s, g2s, g3s, yts, ybs, ytaus, _ = hi.sol(math.log(r83["M_S"]))
    return dict(tag=tag, tanb=tb, M_S=r83["M_S"], g2_L=g2, yb_L=yb, ytau_L=ytau, yt_L=yt, hd=11 * yb * yb + ytau * ytau - 20 / 3 * g2 * g2,
                yb_MS=ybs, ytau_MS=ytaus, yt_MS=yts, g2_MS=g2s, ybSM_MS=sm["yb"], ytauSM_MS=sm["ytau"], Delta_b=thr["Delta_b"],
                Delta_tau=thr["Delta_tau"], d_ne_b=thr["d_ne_b"])


if __name__ == "__main__":
    out = [chain_state(t) for t in ("r2_0.5_0", "b2_0_0")]
    for o in out:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in o.items()})
    json.dump(out, open(os.path.join(HERE, "results_cmp90.json"), "w"), indent=1, default=float)
