"""Doc 94 part B: Bs -> mu mu at the doc 92 route-4 delta = 0 point, with a narrowed uncertainty budget.
 * MSSM/SM ratio R from micrOMEGAs flav (doc 88 flav88 driver): R = BR_mO / 3.41289e-9 (micrOMEGAs' own SM value [C, doc 90]).
 * Variations at the SOFTSUSY-consistent H_d solution (doc 90/92 method): m_b(m_b) +-0.007, alpha_s +-0.0009, M_t +-0.30,
   gluino Delta_b +-10 % and Delta_tau +-20 % (two-loop-size remainders [C]; SOFTSUSY computes the one-loop Delta_b, Delta_tau
   itself, so doc 92's x0/x2 Delta_tau band was far too wide).  Structural [U]: A-normalisation 0, 0.5, 1.5 and trilinear sign s.
 * SM: Bobeth et al. PRL 112 (2014) 101801 semi-numerical formula [R] with 2024-26 inputs; compared with Czaja-Misiak 2024 [R].
 * Data [I]: LHCb Run 1+2+3 (arXiv:2611.00230, Nov 2026), CMS full Run 2 (PLB 842 (2023) 137955), ATLAS Run 1 + 2015-16
   (JHEP 04 (2019) 098); our own BLUE combination [C].  HL-LHC projections [I]: arXiv:2503.24346.
Framework / questions: Shawn Dykes."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc92")); sys.path.insert(0, os.path.join(EXP, "doc88"))
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
MO_SM = 3.41289e-9


def job(a):
    name, kw = a
    import pt92
    pt92.HERE = HERE
    if "mt" in kw: pt92.MT = kw.pop("mt")
    if "alpha_s" in kw: pt92.AS = kw.pop("alpha_s")
    try:
        return pt92.solve(name, **kw)
    except Exception as e:
        return dict(name=name, error=repr(e))


def sm_bobeth(Mt=172.57, als=0.1180, fBs=230.3, Vcb=42.16e-3, ratio=0.982, tauH=1.620):
    """BR = 3.65e-9 R_ta R_s,  R_ta = (Mt/173.1)^3.06 (als/0.1184)^-0.18,
    R_s = (fBs/227.7)^2 (Vcb/0.0424)^2 (|VtbVts/Vcb|/0.980)^2 (tauH/1.615)   [R: Bobeth et al. 2014]"""
    return 3.65e-9 * (Mt / 173.1) ** 3.06 * (als / 0.1184) ** -0.18 * (fBs / 227.7) ** 2 * (Vcb / 0.0424) ** 2 * (ratio / 0.980) ** 2 * (tauH / 1.615)


def blue(vals, sig, corr_parts):
    n = len(vals); C = np.diag(np.array(sig) ** 2)
    for i in range(n):
        for j in range(n):
            if i != j:
                C[i, j] = corr_parts[i] * corr_parts[j]
    Ci = np.linalg.inv(C); w = Ci.sum(1) / Ci.sum()
    return float(w @ vals), float(math.sqrt(1 / Ci.sum())), w.tolist()


if __name__ == "__main__":
    import pt92, scan88
    DB = pt92.DB; MB, MTAU = pt92.MB, pt92.MTAU
    J = [("base", {}), ("mb+", {"mb": MB + 0.007}), ("mb-", {"mb": MB - 0.007}), ("as+", {"alpha_s": 0.1189}), ("as-", {"alpha_s": 0.1171}),
         ("mt+", {"mt": 172.90}), ("mt-", {"mt": 172.30}),
         ("db+10", {"mb": MB / (1 + 0.10 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}), ("db-10", {"mb": MB / (1 - 0.10 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}),
         ("dtau+20", {"mtau": MTAU * (1 + DB["Delta_tau"]) / (1 + 1.2 * DB["Delta_tau"])}), ("dtau-20", {"mtau": MTAU * (1 + DB["Delta_tau"]) / (1 + 0.8 * DB["Delta_tau"])}),
         ("A0", {"anorm": 0.0}), ("A0.5", {"anorm": 0.5}), ("A1.5", {"anorm": 1.5}), ("s+1", {"sgn": +1})]
    cache = os.path.join(HERE, "results_bspts94.json")
    if os.path.exists(cache):
        pts = json.load(open(cache))
    else:
        from multiprocessing import Pool
        with Pool(8) as p:
            pts = p.map(job, J)
        for o in pts:
            if o.get("slha"):
                o.update(scan88.flav(o["slha"]))
        json.dump(pts, open(cache, "w"), indent=1, default=float)
    P = {o["name"]: o for o in pts}
    for o in pts:
        o["R"] = o["bsmumu"] / MO_SM if o.get("bsmumu") else None
        say("B  %-8s tanb=%.2f mA=%.0f mu=%.0f stau1=%.0f chi1=%.0f lsp=%s  R=%.4f" % (o["name"], o["tanb_MZ"], o["A"], o["mu"], o["stau1"], o["chi1"], o["lsp"], o["R"]))
    R0 = P["base"]["R"]
    pairs = [("m_b", "mb+", "mb-"), ("alpha_s", "as+", "as-"), ("M_t", "mt+", "mt-"), ("Delta_b(gluino) +-10%", "db+10", "db-10"), ("Delta_tau +-20%", "dtau+20", "dtau-20")]
    budget = {}
    for lab, a, b in pairs:
        budget[lab] = (P[a]["R"] - P[b]["R"]) / 2
    sR_par = math.sqrt(sum(v * v for v in budget.values()))
    sR_tool = 0.3 * abs(R0 - 1)       # [C] 30 % of the NP shift: micrOMEGAs leading-order Higgs penguin with resummation
    sR = math.hypot(sR_par, sR_tool)
    say("B  R(base) = %.4f ; parametric budget %s ; total parametric %.4f ; NP-calculation (30%% of R-1) %.4f ; total %.4f" % (
        R0, {k: round(v, 4) for k, v in budget.items()}, sR_par, sR_tool, sR))
    struct = {n: P[n]["R"] for n in ("A0", "A0.5", "A1.5", "s+1")}
    say("B  structural [U]: A-normalisation / sign:", {k: round(v, 4) for k, v in struct.items()})
    # SM
    sm_c = sm_bobeth()
    var = dict(fBs=(230.3, 1.3), Vcb=(42.16e-3, 0.51e-3), Mt=(172.57, 0.29), als=(0.1180, 0.0009), tauH=(1.620, 0.007), ratio=(0.982, 0.001))
    parts = {}
    for k, (c, e) in var.items():
        parts[k] = (sm_bobeth(**{k: c + e}) - sm_bobeth(**{k: c - e})) / 2
    nonpar = 0.06 / 3.65 * sm_c
    sm_err = math.sqrt(sum(v * v for v in parts.values()) + nonpar ** 2)
    say("B  SM (Bobeth formula, 2024-26 inputs, inclusive Vcb): %.3f +- %.3f e-9 ; parts %s ; Czaja-Misiak 2024: 3.64 +- 0.12" % (
        sm_c * 1e9, sm_err * 1e9, {k: round(v * 1e9, 3) for k, v in parts.items()}))
    SM, SMe = 3.64e-9, 0.12e-9         # adopted [R: Czaja-Misiak 2024], consistent with the recomputation above
    pred = R0 * SM; pred_e = math.hypot(R0 * SMe, sR * SM)
    pred_excl = pred * 0.90           # exclusive |Vcb| lowers the SM by ~10 % [R: Altmannshofer FPCP 2025]
    say("B  prediction (inclusive Vcb): %.3f +- %.3f e-9 (model part %.3f, SM part %.3f) ; exclusive-Vcb variant %.3f" % (
        pred * 1e9, pred_e * 1e9, sR * SM * 1e9, R0 * SMe * 1e9, pred_excl * 1e9))
    # data
    exps = dict(LHCb_2026=(3.25, 0.291, 0.277, 0.0975), CMS_2023=(3.83, 0.447, 0.415, 0.135), ATLAS_2019=(2.8, 0.8, 0.7, 0.084))
    vals = [v[0] for v in exps.values()]; sig = [(v[1] + v[2]) / 2 for v in exps.values()]; cp = [v[3] for v in exps.values()]
    avg, aerr, w = blue(vals, sig, cp)
    avg2, aerr2, _ = blue(vals[:2], sig[:2], cp[:2])
    say("B  our BLUE average (f_s/f_d correlated) LHCb+CMS+ATLAS: %.3f +- %.3f e-9 (weights %s) ; LHCb+CMS: %.3f +- %.3f" % (
        avg, aerr, [round(x, 3) for x in w], avg2, aerr2))
    def pull(p, pe, m, me):
        return (p - m) / math.hypot(pe, me)
    rows = {}
    for lab, (m, me) in dict(LHCb_2026=(3.25, 0.284), average=(avg, aerr), CMS_2023=(3.83, 0.431)).items():
        rows[lab] = dict(pred=pull(pred * 1e9, pred_e * 1e9, m, me), SM=pull(SM * 1e9, SMe * 1e9, m, me),
                         pred_excl=pull(pred_excl * 1e9, pred_e * 0.9e9, m, me))
        say("B  pulls vs %-9s: delta=0 point %+.2f sigma ; SM %+.2f sigma ; delta=0 with exclusive Vcb %+.2f sigma" % (lab, rows[lab]["pred"], rows[lab]["SM"], rows[lab]["pred_excl"]))
    # structural spread expressed as pulls vs the average
    struct_pull = {k: pull(v * SM * 1e9, math.hypot(v * SMe, sR * SM) * 1e9, avg, aerr) for k, v in struct.items()}
    say("B  structural variants vs average:", {k: round(v, 2) for k, v in struct_pull.items()})
    # HL-LHC
    hl = dict(LHCb_300fb=0.16, CMS_3ab=0.22, ATLAS_3ab=0.365)
    comb = 1 / math.sqrt(sum(1 / x ** 2 for x in hl.values()))
    need_vs_SM = (pred - SM) * 1e9 / 3
    say("B  HL-LHC: combined exp error ~%.3f e-9 (%.1f%%) [uncorrelated approx]; to separate the point from the SM at 3 sigma needs total %.3f e-9 (%.1f%%), i.e. SM theory <= %.3f with exp at HL-LHC" % (
        comb, comb / 3.4 * 100, need_vs_SM, need_vs_SM / 3.64 * 100, math.sqrt(max(need_vs_SM ** 2 - comb ** 2 - (sR * 3.64) ** 2, 0))))
    hl_pull = pull(pred * 1e9, pred_e * 1e9, avg, comb)
    say("B  if the central value stays at %.2f: HL-LHC pull %.2f sigma (with today's theory errors)" % (avg, hl_pull))
    out = dict(points=pts, R_base=R0, budget=budget, sR_par=sR_par, sR_tool=sR_tool, sR=sR, structural=struct, struct_pull_vs_avg=struct_pull,
               SM_recomputed=sm_c, SM_recomputed_err=sm_err, SM_parts=parts, SM_adopted=[SM, SMe], prediction=[pred, pred_e], prediction_exclVcb=pred_excl,
               experiments=exps, average=[avg, aerr, w], average_LHCb_CMS=[avg2, aerr2], pulls=rows, HL=dict(proj=hl, combined=comb, pull_if_central_holds=hl_pull,
               need_total_for_3sigma_vs_SM=need_vs_SM))
    json.dump(out, open(os.path.join(HERE, "results_bs94.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log_bs94.txt"), "w").write("\n".join(LOG) + "\n")
