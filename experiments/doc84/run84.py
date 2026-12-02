"""Doc 84 driver: spectrum and couplings at the doc 83 baseline, then the gravitino/stau constraint scan."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(EXP, "doc83"))
import grav84 as GV            # noqa: E402
import unif83 as U             # noqa: E402
import smdr82                  # noqa: E402

r83 = {(o["tag"], o["method"]): o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json")))}
r77 = json.load(open(os.path.join(EXP, "doc77", "results_rerun77.json")))
b77 = {r["tag"]: r for r in json.load(open(os.path.join(EXP, "doc77", "results_bbn77.json")))}
b81 = {r["tag"]: r for r in json.load(open(os.path.join(EXP, "doc81", "results_bbn81.json")))}

out = dict(checks=dict(c_i=[str(x) for x in GV.c_coeffs()], gstar=GV.gstar_mssm(), omega_over_c=GV.omega_over_c(),
                       omega_ps_over_c=[w / c for w, c in zip(GV.OMEGA_PS, (11, 27, 72))],
                       width_check=GV.width_goldstino_check()), points=[])
print(out["checks"], flush=True)
for tag in TAGS if False else GV.TAGS:
    b = r83[(tag, "full:base")]
    spd = r77[tag]["v4_ewsb2"]["spec"]
    Gd = smdr82.Grid("base"); Gd.Mh_guess = b["Mh"]; Gd.install(U._th)
    U.C.set_matching = lambda mode="doc60": None; U.R2.set_matching = U.C.set_matching
    U.T.thresholds72 = U.thresholds83
    low, hi, sm, thr = U.T.run_up72(b["Mt"], b["tanb"], b["M_S"], U.T.Spec(**spd), 0.1180, sm3=True, mssm3=True)
    MS = b["M_S_phys"]
    g_MS = hi.sol(math.log(MS))[:3]
    gL = hi.sol(math.log(b["Lambda"]))[:3]
    sc = MS / r77[tag]["v4_ewsb2"]["res"]["M_S"]
    m_stau = b77[tag]["m_stau"] * sc
    M_MS = [spd["M1"] * MS, spd["M2"] * MS, spd["M3"] * MS]
    kappa = b81[tag]["kappa_ours"]
    Y = kappa * 1e-13 * m_stau / 100.0

    def gM(TR):
        g = hi.sol(math.log(TR))[:3]
        M = [M_MS[i] * g[i] ** 2 / g_MS[i] ** 2 for i in range(3)]
        return [g[0] * math.sqrt(3 / 5), g[1], g[2]], M

    rows = []
    for mG in np.geomspace(0.1, 0.999 * m_stau, 200):
        om_ntp = mG * Y / GV.RHO_OVER_S
        tau = GV.lifetime_s(m_stau, mG)
        had = 0.5 * m_stau * GV.br_had(m_stau) * Y / GV.bound(GV.UU_1TEV, tau)      # worst case E_had = 0.5 m
        taum = 0.5 * m_stau * Y / GV.bound(GV.TT_1TEV, tau)
        TR = None
        if om_ntp < GV.OMEGA_DM:
            target = GV.OMEGA_DM - om_ntp
            lo, hi_ = 1e2, 1e16
            for _ in range(80):
                mid = math.sqrt(lo * hi_)
                g, M = gM(mid)
                if GV.omega_tp(mid, mG, g, M) > target:
                    hi_ = mid
                else:
                    lo = mid
            TR = math.sqrt(lo * hi_)
        rows.append(dict(mG=mG, omega_ntp=om_ntp, tau=tau, had_ratio=had, taumeson_ratio=taum, TR_for_DM=TR,
                         ok_cbbn=tau < GV.TAU_CBBN, ok_had=had < 1, ok_taum=taum < 1, ok_ntp=om_ntp < GV.OMEGA_DM))
    allowed = [r for r in rows if r["ok_cbbn"] and r["ok_had"] and r["ok_taum"] and r["ok_ntp"] and r["TR_for_DM"]]
    best = max(allowed, key=lambda r: r["TR_for_DM"]) if allowed else None
    g7, M7 = gM(1e7)
    p = dict(tag=tag, M_S=MS, Lambda=b["Lambda"], m_stau=m_stau, m_bino=M_MS[0], m_gluino_MS=M_MS[2],
             chi1_over_stau=b77[tag]["m_chi1_over_m_stau"], kappa=kappa, Y_stau=Y, g_Lambda=list(gL), g_at_1e7=g7, M_at_1e7=M7,
             mG_max_allowed=max(r["mG"] for r in allowed) if allowed else None,
             mG_min_allowed=min(r["mG"] for r in allowed) if allowed else None,
             TR_max_DM=best["TR_for_DM"] if best else None, mG_at_TR_max=best["mG"] if best else None,
             tau_at_TR_max=best["tau"] if best else None, omega_ntp_at_TR_max=best["omega_ntp"] if best else None,
             lepto_ok=(best["TR_for_DM"] > GV.T_LEPTO) if best else False, scan=rows)
    out["points"].append(p)
    print("%-13s M_S=%.0f m_stau=%.0f mchi/mstau=%.2f kappa=%.3f g(1e7)=%s mG allowed %.3g-%.3g GeV, TR_max(DM)=%.3g GeV at mG=%.3g (tau=%.3g s, Om_NTP=%.3g)" % (
        tag, MS, m_stau, p["chi1_over_stau"], kappa, ["%.3f" % x for x in g7], p["mG_min_allowed"] or 0, p["mG_max_allowed"] or 0,
        p["TR_max_DM"] or 0, p["mG_at_TR_max"] or 0, p["tau_at_TR_max"] or 0, p["omega_ntp_at_TR_max"] or 0), flush=True)
json.dump(out, open(os.path.join(HERE, "results_grav84.json"), "w"), separators=(",", ":"), default=float)  # committed file keeps every 4th scan row (thinned for size)
