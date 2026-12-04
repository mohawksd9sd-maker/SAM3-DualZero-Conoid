"""Doc 88 summary: M_h / M_t map over the boundary plane, calibrated to the doc 83 full-SMDR chain, with the
non-degenerate stau threshold (stau88), PDG 2026 inputs, vacuum metastability (vac88), flavour (scan88) and the
literal spectral boundary (bc88 / bcfine88).  Framework/questions: Shawn Dykes."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
# PDG 2026 [I] (pdg.lbl.gov/2026: listings t-quark, Higgs, W; phys. constants)
MH, SMH = 125.13, 0.11
MT, SMT = 172.60, 0.27
MW, SMW = 80.3625, 0.0077
AS, SAS = 0.1180, 0.0009
# theory errors [D, docs 82-83 + this doc]: method spread (full SMDR vs v4) 0.85, Q band 0.40, stau-threshold / higher order 0.30
SIG_TH_H = math.sqrt(0.85 ** 2 + 0.40 ** 2 + 0.30 ** 2)
SIG_TH_T = 0.43                                   # doc 83 Q band on M_t (-0.47/+0.39)
DMT_DAS = 0.73 / 0.001                           # doc 75: dM_t / d alpha_s (0.1171 -> 0.1189: 170.71 -> 172.02)
BSMM_EXP, BSMM_ERR, BSMM_SM, BSMM_SMERR = 3.25e-9, 0.285e-9, 3.64e-9, 0.12e-9   # LHCb Run1-3, arXiv:2611.00230 (Nov 2026; was 3.34+-0.27 HFLAV) [I]; SM Czaja-Misiak [R]

d83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
TAGPT = {"r2_0.5_0": (0.5, 0.0), "r2_0.75_-0.2": (0.75, -0.2), "b2_0.3_-0.6": (0.3, -0.6), "b2_0.8_-0.6": (0.8, -0.6), "b2_0_0": (0.0, 0.0)}
st = {(r["m0"], r["A0"]): r for r in json.load(open(os.path.join(HERE, "results_stau88.json")))}
offs_h = [d83[t]["Mh"] - st[p]["Mh75"] for t, p in TAGPT.items()]
offs_t = [d83[t]["Mt"] - st[p]["Mt75"] for t, p in TAGPT.items()]
oh, ot = float(np.mean(offs_h)), float(np.mean(offs_t))
rows = []
for p, r in sorted(st.items()):
    Mh = r["Mh75"] + oh + r["dMh"]
    Mt = r["Mt75"] + ot
    tag = [t for t, q in TAGPT.items() if q == p]
    if tag:
        Mh, Mt = d83[tag[0]]["Mh"] + r["dMh"], d83[tag[0]]["Mt"]
    s_h = math.hypot(SMH, SIG_TH_H)
    s_t = math.sqrt(SMT ** 2 + SIG_TH_T ** 2 + (DMT_DAS * SAS) ** 2)
    rows.append(dict(m0=p[0], A0=p[1], Mh=Mh, Mt=Mt, dMh_stau=r["dMh"], pull_h=(Mh - MH) / s_h, pull_t=(Mt - MT) / s_t,
                     chi2=((Mh - MH) / s_h) ** 2 + ((Mt - MT) / s_t) ** 2, benchmark=bool(tag)))
chi = [r["chi2"] for r in rows]
mw = {t: d83[t]["MW_at_solution"] for t in d83}
# M_W used as input = PDG 2026: interpolate doc 82 M_W-input runs (80.3559 / 80.3692) + doc 83 shift + stau term
d82 = {(o["tag"], o["method"]): o["res"] for o in json.load(open(os.path.join(EXP, "doc82", "results_unif82_mw.json")))}
b82 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc82", "results_unif82_base.json"))) if o["method"] == "full:base"}
w = (MW - 80.3559) / (80.3692 - 80.3559)
mw_in = {}
for t, p in TAGPT.items():
    a, b = d82[(t, "full:mw80.3559")], d82[(t, "full:mw80.3692")]
    mh = (1 - w) * a["Mh"] + w * b["Mh"] + (d83[t]["Mh"] - b82[t]["Mh"]) + st[p]["dMh"]
    mt = (1 - w) * a["Mt"] + w * b["Mt"]
    mw_in[t] = dict(Mh=mh, Mt=mt, dMh_per_MeV=(b["Mh"] - a["Mh"]) / 13.3)
vac = json.load(open(os.path.join(HERE, "results_vac88.json")))
Svals = [r["S"] for r in vac if r.get("S") is not None and r["S"] > 0]
n_fail = sum(1 for r in vac if r.get("S") == 0)
sc = json.load(open(os.path.join(HERE, "results_scan88_fine.json")))["rows"]
valid = [r for r in sc if r["valid"]]
bmin = min(r["bsmumu"] for r in valid if r.get("bsmumu"))
lim = BSMM_EXP + 2 * math.hypot(BSMM_ERR, BSMM_SMERR)
bs_excl = [r for r in valid if r.get("bsmumu") and r["bsmumu"] / bmin * BSMM_SM > lim]
bc = json.load(open(os.path.join(HERE, "results_bc88.json"))); bcf = json.load(open(os.path.join(HERE, "results_bcfine88.json")))
out = dict(inputs=dict(MH=[MH, SMH], MT=[MT, SMT], MW=[MW, SMW], alpha_s=[AS, SAS], sig_th_h=SIG_TH_H, sig_th_t=SIG_TH_T,
                       bsmumu=[BSMM_EXP, BSMM_ERR], bsmumu_SM=[BSMM_SM, BSMM_SMERR]),
           calib=dict(offset_h=oh, offset_h_spread=float(np.std(offs_h)), offs_h=offs_h, offset_t=ot, offs_t=offs_t),
           rows=rows, chi2_min=min(chi), chi2_max=max(chi), dchi2_max=max(chi) - min(chi),
           Mh_range=[min(r["Mh"] for r in rows), max(r["Mh"] for r in rows)], Mt_range=[min(r["Mt"] for r in rows), max(r["Mt"] for r in rows)],
           MW_output=mw, MW_input_pdg2026=mw_in, alpha_s_needed_for_MT=AS + (MT - float(np.mean([r["Mt"] for r in rows]))) / DMT_DAS,
           vacuum=dict(S_min=min(Svals), n_bounce_failed=n_fail, n_no_deeper=sum(1 for r in vac if r.get("deeper") is False), n=len(Svals), n_below_400=sum(s < 400 for s in Svals), n_below_600=sum(s < 600 for s in Svals),
                       worst=[(r["m0"], r["A0"], r["S"]) for r in sorted([v for v in vac if (v.get("S") or 0) > 0], key=lambda r: r["S"])[:6]]),
           scan=dict(n_points=len(sc), n_valid=len(valid), lsp_counts={k: sum(r.get("lsp") == k for r in valid) for k in set(r.get("lsp") for r in valid)},
                     damu_max=max(r["damu"] for r in valid if r.get("damu")), bsg_range=[min(r["bsg"] for r in valid if r.get("bsg")), max(r["bsg"] for r in valid if r.get("bsg"))],
                     bsmumu_decoupled=bmin, bsmumu_limit=lim, n_bsmumu_excluded=len(bs_excl),
                     mA_max_excluded=max((r["A"] for r in bs_excl), default=None)),
           spectral_bc=dict(coeffs=bc["coeffs_ncmssm"], A=bc["A_ncmssm"],
                            delta0={r["var"] + ("+" if r["sgn"] > 0 else "-"): {k: r.get(k) for k in ("valid", "lsp", "stau1", "chi1", "A", "h", "bsmumu", "bsg", "damu", "gluino", "stop1", "flags")}
                                    for r in bc["rows"] if abs(r["delta"]) < 1e-9},
                            fine=[{k: r.get(k) for k in ("var", "delta", "valid", "lsp", "stau1", "chi1", "omega_full", "omega_nocoann", "h", "A", "gluino")} for r in bcf]))
json.dump(out, open(os.path.join(HERE, "results_sum88.json"), "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k not in ("rows", "spectral_bc")}, indent=1, default=float))
for r in rows:
    print("%.2f %+.2f Mh %.2f (stau %+.2f) Mt %.2f pulls %+.2f %+.2f%s" % (r["m0"], r["A0"], r["Mh"], r["dMh_stau"], r["Mt"], r["pull_h"], r["pull_t"], " *" if r["benchmark"] else ""))
print(json.dumps(out["spectral_bc"]["delta0"], indent=0, default=float))

# ---- conditional selection by Bs->mumu (SOFTSUSY m_A; the doc 77/83 chain m_A is ~2x larger -> condition [C]) ----
okr = [r for r in valid if r["bsmumu"] / out["scan"]["bsmumu_decoupled"] * BSMM_SM < out["scan"]["bsmumu_limit"]]
okp = {(r["m0"], r["A0"]) for r in okr}
out["bsmumu_region"] = dict(n_allowed=len(okr), m0_max=max(r["m0"] for r in okr), A0_range=[min(r["A0"] for r in okr), max(r["A0"] for r in okr)],
                            stau1_range=[min(r["stau1"] for r in okr), max(r["stau1"] for r in okr)],
                            gluino_range=[min(r["gluino"] for r in okr), max(r["gluino"] for r in okr)],
                            stop1_range=[min(r["stop1"] for r in okr), max(r["stop1"] for r in okr)],
                            mA_min=min(r["A"] for r in okr),
                            calib_points_allowed=[(r["m0"], r["A0"], r["Mh"]) for r in rows if (r["m0"], r["A0"]) in okp],
                            calib_points_excluded=[(r["m0"], r["A0"], r["Mh"]) for r in rows if (r["m0"], r["A0"]) not in okp])
a = [x[2] for x in out["bsmumu_region"]["calib_points_allowed"]]
out["bsmumu_region"]["Mh_range_allowed"] = [min(a), max(a)]
json.dump(out, open(os.path.join(HERE, "results_sum88.json"), "w"), indent=1, default=float)
print(json.dumps(out["bsmumu_region"], indent=1, default=float))
