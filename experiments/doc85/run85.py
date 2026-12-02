"""Doc 85 driver.  Framework/questions: Shawn Dykes."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(EXP, "doc84"))
import bary85 as B, dy85 as DY, grav84 as GV   # noqa: E402

d84 = json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))
out = dict(checks={}, flat={}, points=[])
out["checks"]["harvey_turner_SM"] = str(B.harvey_turner(3, 1)); out["checks"]["harvey_turner_MSSM"] = str(B.harvey_turner(3, 2))
out["checks"]["sigma_Z_ll_13TeV_LO_nb"] = DY.sigma_z_ll_nb(13000.0)
out["checks"]["sigma_Z_ll_13TeV_ATLAS_nb"] = 1.981   # [I] arXiv:1603.09222
for k in B.DIRECTIONS:
    n, kk = B.lifting_order(k)
    out["flat"][k] = dict(n=n, power=kk, B_minus_L=str(B.BL(B.DIRECTIONS[k])))
out["nonthermal_TR_min"] = B.nonthermal_TR_min()
print(out["checks"], out["flat"], "nonthermal T_R,min = %.3g GeV" % out["nonthermal_TR_min"], flush=True)
C = 2.998e8
for p in d84["points"]:
    tag, m = p["tag"], p["m_stau"]
    scan = [r for r in p["scan"] if r["ok_cbbn"] and r["ok_had"] and r["ok_taum"] and r["ok_ntp"] and r["TR_for_DM"]]
    TRmax = p["TR_max_DM"]
    mphi = 0.4 * p["M_S"]      # LH_u flat-direction mass ~ slepton scale [C] (msl ~ 0.29-0.54 M_S)
    row = dict(tag=tag, M_S=p["M_S"], TR_max=TRmax, m_phi=mphi)
    # (a) Affleck-Dine
    for lab, ad, ra in (("natural", 1.0, 1.0), ("A~m32", 1.0, p["mG_at_TR_max"] / mphi)):
        mnu, M = B.m_nu1_needed(TRmax, mphi, a_delta=ad, mA_over_mphi=ra)
        row["LHu_" + lab] = dict(m_nu1_eV=mnu * 1e9, M=M, M_over_MP=M / B.MPBAR)
    Y6, phi6 = B.Y_AD(6, TRmax, mphi, B.MPBAR)
    row["udd_Y_natural"] = Y6; row["udd_phi_osc"] = phi6; row["udd_delta_needed"] = B.YB_OBS / (float(B.C_SPH_SM) * Y6)
    # (b) non-thermal leptogenesis
    row["nonthermal_ok"] = TRmax >= out["nonthermal_TR_min"]
    row["nonthermal_window_mG"] = [r["mG"] for r in scan if r["TR_for_DM"] >= out["nonthermal_TR_min"]][:1] + \
                                  [r["mG"] for r in scan if r["TR_for_DM"] >= out["nonthermal_TR_min"]][-1:]
    # (2) stau
    taus = [r["tau"] for r in scan]
    row["stau"] = dict(m=m, tau_min_s=min(taus), tau_max_s=max(taus), ctau_min_m=C * min(taus))
    for rs in (13600.0, 14000.0):
        row["stau"]["sigma_fb_%d" % rs] = DY.sigma_stau_fb(m, rs)
    row["stau"]["N_run3_300"] = 300 * row["stau"]["sigma_fb_13600"]
    row["stau"]["N_hl_3000"] = 3000 * row["stau"]["sigma_fb_14000"]
    out["points"].append(row)
    print(tag, json.dumps({k: v for k, v in row.items()}, default=float), flush=True)
# validation of DY against a cross-section scale at the LHC HSCP limit point: sigma(420 GeV, 13 TeV)
out["checks"]["sigma_stau_420GeV_13TeV_fb"] = DY.sigma_stau_fb(420.0, 13000.0)
print("sigma(420 GeV stau, 13 TeV) LO = %.3g fb" % out["checks"]["sigma_stau_420GeV_13TeV_fb"])
json.dump(out, open(os.path.join(HERE, "results85.json"), "w"), indent=1, default=float)
