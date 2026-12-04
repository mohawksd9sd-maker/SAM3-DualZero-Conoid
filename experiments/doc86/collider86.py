"""Doc 86 (1): heavy-stable-charged-particle (HSCP) signature of the stau NLSP at the 5 points.
Framework/questions: Shawn Dykes.

Pieces [D] (computed here):
 * sigma_LO(pp -> stau1 stau1*), our own LO Drell-Yan (doc 85 dy85.py amplitudes) now with the stau L-R mixing
   from the SOFTSUSY staumix block (Z coupling T3 |F11|^2 - Q sW^2), CT14lo, mu = m(stau stau);
 * an independent LO cross-check with MadGraph5_aMC@NLO 3.5.6 (MSSM_SLHA2 UFO, nn23lo1, default dynamic scale)
   on the full doc 86 spectra (mg_lo86.dat) and every other open sparticle pair ("cascade": sleptons, sneutrinos,
   neutralinos, charginos; each ends in two staus because of R-parity and the stau NLSP);
 * the QCD K-factor: MG5_aMC fixed-order NLO of pp -> l+l- above m_ll = 2 m_stau (kfactor86.dat).  It is applied
   two ways: K_same = NLO/LO (same PDF, MG5_aMC) and K_eff = sigma_NLO(aMC, l l, m_ll > 2m) / sigma_LO(our code,
   l l, m_ll > 2m), which also absorbs the alpha / EW-scheme and PDF difference between our LO and aMC.  Using the
   l+l- K-factor for a scalar pair is an approximation [D, approximation]: same q qbar -> gamma*/Z initial state;
   the scalar-vs-fermion difference sits in the finite virtual part (not computed);
 * b bbar -> H -> stau1 stau1*: an upper bound (tree-level couplings, every term taken with |.|, BR <= Gamma/
   Gamma(H -> b bbar)), CT14lo b-PDF.
Experimental inputs [I] (public HEPData tables, limits/):
 * CMS, arXiv:2410.09164 (JHEP 2025), 13 TeV, 101 fb^-1, direct stau pair, "mass method" observed and expected
   95% CL sigma upper limits, 0.308-1.029 TeV (HEPData ins2840007, 'Appendix Figure 16 right');
 * ATLAS, JHEP 07 (2025) 140, 13 TeV, 140 fb^-1, di-track search, detector-stable staus, 0.2-0.7 TeV
   (HEPData 158643, 'Figure_figaux_07').
 Above the last tabulated mass the limit is held flat (high-mass plateau; background-free regime) [C].
HL-LHC projection [D, with [C] choices]: the CMS expected limit is turned into an effective acceptance x efficiency
 eps = N95 / (sigma_exp L), N95 = 3 (zero background), and the event count at 14 TeV, 3 ab^-1 is
 N = sigma_best(14) * 3000 fb^-1 * eps.  Exclusion if N >= 3, discovery-level if N >= 5 (B ~ 0)."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc85")); sys.path.insert(0, HERE)
import dy85 as DY            # noqa: E402
import spectra86 as SP       # noqa: E402

TAGS = SP.TAGS
GEV2_TO_FB = DY.GEV2_TO_FB


def slha_block(path, name):
    out, blk = {}, None
    for ln in open(path):
        if ln[:5].upper() == "BLOCK":
            blk = ln.split()[1].upper(); continue
        s = ln.split("#")[0].split()
        if blk == name.upper() and s:
            out[tuple(int(x) for x in s[:-1])] = float(s[-1])
    return out


def shat_stau_mixed(s, m, Qq, T3q, F11sq):
    if s <= 4 * m * m:
        return 0.0
    b = math.sqrt(1 - 4 * m * m / s)
    gst = DY.gz(-0.5 * F11sq, -1.0)
    tot = sum(abs(DY.amp(s, Qq, gq, -1.0, gst)) ** 2 for gq in (DY.gz(T3q, Qq), DY.gz(0.0, Qq)))
    return tot * s * b ** 3 / (96 * math.pi) / 3


def sigma_stau_fb(m, sqrt_s, F11sq=0.0):
    fn = lambda s, Qq, T3q: shat_stau_mixed(s, m, Qq, T3q, F11sq)
    return DY.hadronic(sqrt_s, fn, 2 * m * 1.0001, min(sqrt_s * 0.999, 2 * m + 6000.0), lambda M: M) * GEV2_TO_FB


def sigma_ll_fb(mll_min, sqrt_s):
    return DY.hadronic(sqrt_s, DY.shat_ll, mll_min, min(sqrt_s * 0.999, mll_min + 6000.0), lambda M: M) * GEV2_TO_FB


def read_limits():
    def rd(path, label):
        rows, take = [], False
        for ln in open(path):
            if ln.startswith(label) or label in ln.split(",")[-1] and ln[:1] in "$M":
                take = True; rows = []; continue
            if take:
                s = ln.strip().split(",")
                if len(s) != 2 or s[1] == "n/a" or not s[0][:1].isdigit():
                    if rows: break
                    continue
                rows.append((float(s[0]), float(s[1])))
        return rows
    L = os.path.join(HERE, "limits")
    cms_obs = [(m * 1e3, x * 1e3) for m, x in rd(os.path.join(L, "cms_Appendix_Figure_16_right.csv"), "Observed")]
    cms_exp = [(m * 1e3, x * 1e3) for m, x in rd(os.path.join(L, "cms_Appendix_Figure_16_right.csv"), "Median expected")]
    at_obs = [(m, x * 1e3) for m, x in rd(os.path.join(L, "stable_obs.csv"), "Mass [GeV]")]
    at_exp = [(m, x * 1e3) for m, x in rd(os.path.join(L, "stable_exp.csv"), "Mass [GeV]")]
    return dict(cms_obs=cms_obs, cms_exp=cms_exp, atlas_obs=at_obs, atlas_exp=at_exp)


def interp_limit(tab, m):
    ms = np.array([a for a, _ in tab]); xs = np.array([b for _, b in tab])
    o = np.argsort(ms); ms, xs = ms[o], xs[o]
    if m >= ms[-1]:
        return float(xs[-1])
    return float(np.exp(np.interp(m, ms, np.log(xs))))


def read_dat(path):
    out = {}
    for ln in open(path):
        s = ln.split()
        if len(s) >= 4:
            out[tuple(s[:3])] = float(s[3])
    return out


def h_resonance_bound(tag, sqrt_s):
    """Upper bound on sigma(b bbar -> H -> stau1 stau1*) in fb (narrow width, tree-level couplings, |.| on each term)."""
    path = os.path.join(HERE, "slha", "%s.slha" % tag)
    mass = SP.read_mass(path)
    mH, m1 = mass[35], mass[1000015]
    if mH <= 2 * m1:
        return 0.0, dict(mH=mH, open=False)
    tb = slha_block(path, "MINPAR")[(3,)]
    mu = abs(slha_block(path, "HMIX")[(1,)]); Atau = abs(slha_block(path, "AE")[(3, 3)])
    F = slha_block(path, "STAUMIX"); s2t = abs(2 * F[(1, 1)] * F[(1, 2)])
    v, MZ, SW2, mtau, mb_run, GF = 246.22, 91.1876, 0.2312, 1.777, 2.4, 1.1663787e-5
    lam = (2 * MZ ** 2 / v) * SW2 + 2 * mtau ** 2 * tb / v + (mtau / v) * (Atau * tb + mu) * s2t
    lam *= math.sqrt(2)                                   # safety factor on normalisation conventions
    b = math.sqrt(1 - 4 * m1 * m1 / mH ** 2)
    G_st = lam ** 2 * b / (16 * math.pi * mH)
    G_bb = 3 * GF * mb_run ** 2 * mH * tb ** 2 / (4 * math.sqrt(2) * math.pi)
    BR = G_st / G_bb
    # sigma(b bbar -> H) = (4 pi^2 / 9) (Gamma_bb / M) (1/S) int dx/x [b(x) bbar(tau/x) + (x <-> )]
    S = sqrt_s ** 2; tau = mH ** 2 / S; Q = mH / 4
    xs = np.geomspace(tau * 1.0001, 0.9999, 2000)
    Qa = np.full_like(xs, Q)
    f = lambda pid, x: DY.PDF.xfxQ(pid, x, Qa, grid=False) / x
    lum = 2 * f(5, xs) * f(-5, tau / xs) / xs
    sig = (4 * math.pi ** 2 / 9) * (G_bb / mH) * np.trapezoid(lum, xs) / S * GEV2_TO_FB
    return 2 * sig * BR, dict(mH=mH, open=True, lam_bound=lam, BR_bound=BR, sigma_bbH_fb=sig)   # x2 for gg -> H


def reach_mass(sqrt_s, lumi, eps, N, F11sq, K):
    lo, hi = 300.0, 3000.0
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if sigma_stau_fb(mid, sqrt_s, F11sq) * K * lumi * eps >= N: lo = mid
        else: hi = mid
    return lo


def run():
    lim = read_limits()
    kf = read_dat(os.path.join(HERE, "kfactor86.dat"))
    mg = read_dat(os.path.join(HERE, "mg_lo86.dat"))
    sp = json.load(open(os.path.join(HERE, "spectra86.json")))
    out = dict(limits={k: v for k, v in lim.items()}, points=[], checks={})
    # effective efficiency from the CMS expected limit at the highest tabulated masses (plateau)
    L_CMS = 101.0
    eps = {m: 3.0 / (x * L_CMS) for m, x in lim["cms_exp"]}
    out["checks"]["eps_eff_cms"] = eps
    EPS = eps[max(eps)]
    out["checks"]["eps_used"] = EPS
    for t in TAGS:
        m = sp[t]["masses"]["1000015"]
        F = slha_block(os.path.join(HERE, "slha", "%s.slha" % t), "STAUMIX"); F11sq = F[(1, 1)] ** 2
        row = dict(tag=t, m_stau=m, F11sq=F11sq, sigma={})
        mll = {"r2_0.5_0": 5552, "r2_0.75_-0.2": 7612, "b2_0.3_-0.6": 1746, "b2_0.8_-0.6": 6708, "b2_0_0": 3144}[t]
        row["mll_cut_for_K"] = mll
        for E, rs in (("6500", 13000.0), ("7000", 14000.0)):
            lo = sigma_stau_fb(m, rs, F11sq)
            lo_pure = sigma_stau_fb(m, rs, 0.0)
            ll_ours = sigma_ll_fb(mll, rs)
            nlo, lo_amc = kf[(E, str(mll), "NLO")] * 1e3, kf[(E, str(mll), "LO")] * 1e3
            K_same, K_eff = nlo / lo_amc, nlo / ll_ours
            mg_d, mg_c = mg[(t, E, "direct")] * 1e3, mg[(t, E, "cascade")] * 1e3
            casc_frac = mg_c / mg_d
            hres, hinfo = h_resonance_bound(t, rs)
            best = lo * K_eff * (1 + casc_frac)
            band = [min(lo * K_same, mg_d * K_same, lo * K_eff), max(lo * K_same, mg_d * K_same, lo * K_eff)]
            row["sigma"][str(int(rs))] = dict(LO_ours=lo, LO_ours_pure_R=lo_pure, LO_MG=mg_d, cascade_MG=mg_c,
                                              cascade_fraction=casc_frac, K_same=K_same, K_eff=K_eff,
                                              ll_LO_ours=ll_ours, ll_LO_aMC=lo_amc, ll_NLO_aMC=nlo,
                                              H_resonance_bound=hres, H_info=hinfo,
                                              best=best, band=[band[0] * (1 + casc_frac), band[1] * (1 + casc_frac)])
        s13 = row["sigma"]["13000"]
        row["cms_obs_UL_fb"] = interp_limit(lim["cms_obs"], m)
        row["cms_exp_UL_fb"] = interp_limit(lim["cms_exp"], m)
        row["atlas_obs_UL_fb"] = interp_limit(lim["atlas_obs"], m)
        row["ratio_to_cms_obs"] = s13["band"][1] / row["cms_obs_UL_fb"]
        row["excluded_now"] = row["ratio_to_cms_obs"] >= 1
        s14 = row["sigma"]["14000"]
        row["N_produced_HL"] = [3000 * s14["band"][0], 3000 * s14["best"], 3000 * s14["band"][1]]
        row["N_selected_HL"] = [x * EPS for x in row["N_produced_HL"]]
        row["HL_excludable"] = row["N_selected_HL"][0] >= 3
        row["HL_discovery"] = row["N_selected_HL"][0] >= 5
        # background-dominated worst case: expected limit scales as 1/sqrt(L) (no gain from 13 -> 14 TeV assumed)
        row["HL_UL_bkg_dominated_fb"] = row["cms_exp_UL_fb"] * math.sqrt(L_CMS / 3000.0)
        row["HL_UL_bkg_free_fb"] = row["cms_exp_UL_fb"] * (L_CMS / 3000.0)
        row["HL_excludable_bkg_dominated"] = s14["band"][0] >= row["HL_UL_bkg_dominated_fb"]
        # Run 3 (13.6 TeV, 300 fb^-1): scale our LO, K from 14 TeV
        lo136 = sigma_stau_fb(m, 13600.0, F11sq)
        row["N_selected_run3"] = lo136 * s14["K_eff"] * (1 + s14["cascade_fraction"]) * 300 * EPS
        out["points"].append(row)
        print(t, json.dumps({k: row[k] for k in ("m_stau", "ratio_to_cms_obs", "N_produced_HL", "N_selected_HL",
                                                 "N_selected_run3")}), json.dumps(row["sigma"], default=float), flush=True)
    K14 = out["points"][2]["sigma"]["14000"]["K_eff"]
    out["reach_HL_excl_GeV"] = reach_mass(14000.0, 3000.0, EPS, 3.0, 0.0, K14)
    out["reach_HL_5ev_GeV"] = reach_mass(14000.0, 3000.0, EPS, 5.0, 0.0, K14)
    out["checks"]["sigma_LO_ours_873_13TeV_noMix"] = sigma_stau_fb(872.8189, 13000.0)
    print("HL reach: excl %.0f GeV, 5 events %.0f GeV, eps = %.3f" % (out["reach_HL_excl_GeV"], out["reach_HL_5ev_GeV"], EPS))
    return out


if __name__ == "__main__":
    o = run()
    json.dump(o, open(os.path.join(HERE, "results_collider86.json"), "w"), indent=1, default=float)
