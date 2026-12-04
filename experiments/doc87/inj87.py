"""Doc 87 (2b): energy injection per stau decay and the hadronic-BBN constraint, computed here.
Framework/questions: Shawn Dykes.

Chain [D unless marked]:
 1. Hadronic BR and m_qqbar spectrum per point (br87.py / results_br87.json), both interference signs.
 2. Hadron yields vs m_qqbar from PYTHIA 8.318 (results_pythia87.json); the q qbar system is boosted to the stau rest
    frame with gamma = E_V/Q, E_V = 0.6 (m^2 + Q^2)/(2m) [C, ~average of the Dalitz range]; neutron kinetic energies
    are scaled by that gamma.  tau decays: PYTHIA meson yields per tau.
 3. Fate of each species in the plasma at 1 s < t < 1e4 s:
    * charged hadrons (p, pbar, pi+-, K+-) stop electromagnetically before any nuclear interaction (checked here:
      e+- Coulomb stopping time vs nuclear collision time, ratio << 1 for t < 1e4 s);
    * stopped pi+-, K- convert p <-> n with threshold <sigma v> [I, measured meson-nucleon rates as tabulated by
      Reno & Seckel 1988]: 1.7 mb (pi+ n), 1.5 mb x Sommerfeld (pi- p), 10 mb (K- p, half ending as n) [I/C];
    * pbar, nbar annihilate on p, n or 4He (geometric weights; on 4He: T or 3He) [C];
    * energetic neutrons cascade: elastic/inelastic np and n4He collisions until T_kin < 20 MeV (4He breakup threshold);
      in inelastic np the leading nucleon is a neutron half the time [C]; each inelastic n4He destroys one 4He, giving
      D : T : 3He = 0.30 : 0.35 : 0.35 [C] (with the nucleons that balance baryon number); cross-sections are
      approximate fits to NN and n-4He data [I, +-30 %].  The 4He density is scaled to its value at time t inside the
      network (no 4He to break before ~200 s).
    * electromagnetic energy (tau leptons' photons/electrons, pi0) cannot photodissociate: E_C = m_e^2/(22 T) < 2.22 MeV
      until T = 5.3 keV, t = 4.7e4 s (computed here), beyond every combined ceiling found (tau <= 1.5e3 s).
 4. AlterBBN network (v1.4-based, github espensem/AlterBBN_master) with these sources added inside its implicit step
    (alterbbn_inj_patch87.diff, driver inj_bbn.c); output Yp, D/H, 3He/H, 7Li/H.  Bounds [I]: Yp = 0.2449 +- 0.0040 (Aver et al. 2015); D/H =
    (2.527 +- 0.030)e-5 (Cooke et al. 2018).  Criterion [C]: Yp < 0.2529 and |Delta(D/H)| / (D/H)_SBBN < 6 % (2 sigma,
    observation and nuclear-rate error combined); 3He/D < 1.0 [C, protosolar bound [I]].  7Li and 6Li are reported only.
Leftover citation-only / chosen inputs are listed in doc 87."""
import json, math, os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
BBN = os.environ.get("INJ_BBN", "/workspace/tools/alterbbn/abbn_inj/inj_bbn.x")   # build: AlterBBN + alterbbn_inj_patch87.diff + inj_bbn.c
MPBAR = 2.435e18; HBAR = 6.582e-25; ETA = 6.1e-10
NB_OVER_S = ETA / 7.04
MN = 0.9396
YP_OBS, YP_ERR = 0.2449, 0.0040
DH_TOL = 0.06
TAU_MESON = dict(pip=0.479, pim=0.477, Km=0.011)   # overwritten from PYTHIA

# cross-sections [mb] vs neutron kinetic energy [GeV]  (approximate data fits, +-30 %) [I]
XS = dict(
    np_el=([0.02, 0.05, 0.1, 0.2, 0.4, 1.0, 10.0, 1e4], [480, 170, 73, 43, 33, 24, 10, 7]),
    np_in=([0.3, 0.6, 1.0, 3.0, 10.0, 1e4], [0.01, 10, 20, 28, 30, 35]),
    he_in=([0.02, 0.025, 0.05, 0.1, 0.3, 1.0, 10.0, 1e4], [0.01, 50, 100, 100, 95, 105, 110, 120]),
    he_el=([0.02, 0.05, 0.1, 0.3, 1.0, 10.0, 1e4], [900, 400, 200, 80, 50, 40, 40]),
)
NHE_OVER_NP = (0.247 / 4) / (1 - 0.247)
E_TH = 0.020


def xs(name, E):
    x, y = XS[name]
    if E <= x[0]:
        return y[0] if name in ("np_el", "he_el") else 0.0
    return float(np.exp(np.interp(math.log(E), np.log(x), np.log(y))))


def cascade(E0, sig_he_scale=1.0, n_grid=400):
    """Expected (4He destroyed, surviving thermal neutron) per neutron of kinetic energy E0 [GeV]."""
    Es = np.geomspace(E_TH, max(E0, E_TH * 1.0001), n_grid)
    Nd = np.zeros(n_grid); S = np.ones(n_grid)
    lE = np.log(Es)

    def at(arr, E):
        if E <= E_TH:
            return 0.0 if arr is Nd else 1.0
        return float(np.interp(math.log(E), lE, arr))
    for i, E in enumerate(Es):
        if i == 0:
            continue
        a = xs("np_el", E); b = xs("np_in", E)
        c = NHE_OVER_NP * xs("he_in", E) * sig_he_scale; d = NHE_OVER_NP * xs("he_el", E)
        tot = a + b + c + d
        # fractions; continuing energies 0.5 E (np, n4He inelastic), 0.68 E (n4He elastic)
        Nd[i] = (a * at(Nd, 0.5 * E) + b * 0.5 * at(Nd, 0.5 * E) + c * (1 + at(Nd, 0.5 * E)) + d * at(Nd, 0.68 * E)) / tot
        S[i] = (a * at(S, 0.5 * E) + b * 0.5 * at(S, 0.5 * E) + c * at(S, 0.5 * E) + d * at(S, 0.68 * E)) / tot
    return float(Nd[-1]), float(S[-1])


def yields_per_event(pt, py, eta_key, fD=0.30, sig_he_scale=1.0):
    """Per hadronic event: n, p, D, T, 3He, 4He destroyed, pbar, nbar, pi+, pi-, K- (after the cascade)."""
    Qs = np.array(pt["Q"]); spec = np.array(pt[eta_key]); m = pt["m_stau"]
    PQ = np.array(py["Q"]); eb = np.array(py["ebins"]); ec = np.sqrt(eb[1:] * eb[:-1])
    tot = np.trapezoid(spec, Qs)
    acc = dict(n=0., p=0., D=0., T=0., He3=0., HeDest=0., pbar=0., nbar=0., pip=0., pim=0., Km=0.)
    fT = f3 = (1 - fD) / 2
    for Q, w in zip(Qs, spec):
        lq = np.log(np.clip(Q, PQ[0], PQ[-1]))
        mult = {k: float(np.interp(lq, np.log(PQ), [r["mult"][k] for r in py["qq"]])) for k in py["qq"][0]["mult"]}
        hspec = np.array([float(np.interp(lq, np.log(PQ), [r["nspec"][j] for r in py["qq"]])) for j in range(len(ec))])
        gam = max(1.0, 0.6 * (m * m + Q * Q) / (2 * m) / Q)
        # neutrons (spectrum is n + nbar; scale to the neutron count)
        nfrac = mult["n"] / max(mult["n"] + mult["nbar"], 1e-12)
        HeD = 0.0; Sn = 0.0
        for Ek, h in zip(ec, hspec):
            if h <= 0:
                continue
            Elab = gam * (Ek + MN) - MN
            nd, s = cascade_cached(Elab, sig_he_scale)
            HeD += h * nfrac * nd; Sn += h * nfrac * s
        nn = mult["n"]
        # baryon bookkeeping per 4He destruction: D: +D +p +n ; T: +T +p ; 3He: +3He +n
        dn = Sn + HeD * (fD + f3); dp = mult["p"] + (nn - Sn) + HeD * (fD + fT)
        for k, v in (("n", dn), ("p", dp), ("D", HeD * fD), ("T", HeD * fT), ("He3", HeD * f3), ("HeDest", HeD),
                     ("pbar", mult["pbar"]), ("nbar", mult["nbar"]), ("pip", mult["pi+"]), ("pim", mult["pi-"]),
                     ("Km", mult["K-"])):
            acc[k] += w * v
    return {k: float(v) for k, v in acc.items()}, tot


_CC = {}


def cascade_cached(E, s):
    key = (round(math.log(max(E, 1e-6)), 2), s)
    if key not in _CC:
        _CC[key] = cascade(math.exp(key[0]), s)
    return _CC[key]


def norm_yields(pt, py, eta_key, **kw):
    """Spectrum-weighted average per hadronic event (trapezoid in Q)."""
    Qs = np.array(pt["Q"]); spec = np.array(pt[eta_key])
    PQ = np.array(py["Q"])
    keys = ["n", "p", "D", "T", "He3", "HeDest", "pbar", "nbar", "pip", "pim", "Km"]
    per_Q = []
    for i in range(len(Qs)):
        sub = dict(pt); sub["Q"] = [Qs[i]]; sub[eta_key] = [1.0]
        y, _ = yields_per_event(sub, py, eta_key, **kw)
        per_Q.append([y[k] for k in keys])
    per_Q = np.array(per_Q)
    w = np.trapezoid(spec, Qs)
    return {k: float(np.trapezoid(spec * per_Q[:, j], Qs) / w) for j, k in enumerate(keys)}


def lifetime_s(m, mG):
    return HBAR / (m ** 5 / (48 * math.pi * mG ** 2 * MPBAR ** 2) * (1 - (mG / m) ** 2) ** 4)


def run_bbn(tau, nX0, Bh, y, tau_mes):
    args = [BBN] + ["%.6e" % v for v in (tau, nX0, Bh, y["n"], y["p"], y["D"], y["T"], y["He3"], y["HeDest"],
                                          y["pbar"], y["nbar"], Bh * y["pip"] + tau_mes["pip"],
                                          Bh * y["pim"] + tau_mes["pim"], Bh * y["Km"] + tau_mes["Km"])]
    o = subprocess.run(args, capture_output=True, text=True).stdout.split()
    return dict(Yp=float(o[0]), DH=float(o[1]), He3H=float(o[2]), Li7H=float(o[3]), Li6H=float(o[4]))


def sbbn():
    o = subprocess.run([BBN], capture_output=True, text=True).stdout.split()
    return dict(Yp=float(o[0]), DH=float(o[1]), He3H=float(o[2]), Li7H=float(o[3]), Li6H=float(o[4]))


HE3D_MAX = 1.0      # protosolar 3He/D upper bound [I, Geiss-Gloeckler type; ~0.8-1 used in the literature] [C: 1.0]


def failing(res, ref):
    f = []
    if res["Yp"] >= YP_OBS + 2 * YP_ERR: f.append("Yp")
    if abs(res["DH"] / ref["DH"] - 1) >= DH_TOL: f.append("D/H")
    if res["He3H"] / res["DH"] >= HE3D_MAX: f.append("3He/D")
    return f


def ok(res, ref):
    return not failing(res, ref)


def em_threshold():
    me = 0.511e-3
    Tc = me ** 2 / (22 * 2.224e-3)            # GeV
    return Tc * 1e6, 1.32 / (Tc * 1e3) ** 2   # keV, s


def stopping_check(T_mev, E_gev=1.0):
    """Proton: e+- Coulomb stopping time vs nuclear collision time (40 mb), at temperature T."""
    me = 0.511; nb = ETA * 2 * 1.2020569 / math.pi ** 2 * T_mev ** 3 / 197.327 ** 3 * 1e39   # cm^-3
    ne = 4 * (me * T_mev / (2 * math.pi)) ** 1.5 * math.exp(-me / T_mev) / 197.327 ** 3 * 1e39 + nb
    re = 2.818e-13
    dEdx = 4 * math.pi * re ** 2 * me * ne * 20.0            # MeV/cm, beta ~ 1, ln Lambda ~ 20
    t_stop = E_gev * 1e3 / (dEdx * 3e10)
    t_nuc = 1 / (nb * 40e-27 * 3e10)
    return t_stop / t_nuc


if __name__ == "__main__":
    br = json.load(open(os.path.join(HERE, "results_br87.json")))
    py = json.load(open(os.path.join(HERE, "results_pythia87.json")))
    tm = py["tau"]["436.0"]["mult"]
    TAU_MESON.update(pip=tm["pi+"], pim=tm["pi-"], Km=tm["K-"])
    d84 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))["points"]}
    ref = sbbn()
    cb = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc86", "results_cbbn86.json")))["points"]}
    out = dict(sbbn=ref, em_threshold_keV_s=em_threshold(),
               stopping_over_nuclear=dict((str(T), stopping_check(T)) for T in (1.0, 0.1, 0.03, 0.01)),
               cascade_1GeV=cascade(1.0), cascade_10GeV=cascade(10.0), cascade_100GeV=cascade(100.0), points=[])
    print("SBBN", ref, "EM", out["em_threshold_keV_s"], "stop/nuc", out["stopping_over_nuclear"],
          "cascade 1/10/100 GeV", out["cascade_1GeV"], out["cascade_10GeV"], out["cascade_100GeV"], flush=True)
    VARIANTS = dict(nominal=dict(eta="spec_eta+1", fD=0.30, s=1.0, br="mG1_eta+1"),
                    conservative=dict(eta="spec_eta-1", fD=0.60, s=1.3, br="mG1_eta-1"),
                    optimistic=dict(eta="spec_eta+1", fD=0.15, s=0.7, br="mG1_eta+1"),
                    cascade_x10=dict(eta="spec_eta-1", fD=0.30, s=1.0, br="mG1_eta-1", x=10.0),
                    cascade_x100=dict(eta="spec_eta-1", fD=0.30, s=1.0, br="mG1_eta-1", x=100.0))
    for pt in br["points"]:
        t = pt["tag"]; p84 = d84[t]; m = pt["m_stau"]
        nX0 = p84["Y_stau"] / NB_OVER_S
        row = dict(tag=t, m_stau=m, nX0=nX0, variants={})
        for vn, v in VARIANTS.items():
            y = norm_yields(pt, py, v["eta"], fD=v["fD"], sig_he_scale=v["s"])
            if v.get("x"):     # stress test: 4He-breakup yields x10 (size of the discrepancy with the cited curves)
                for k in ("D", "T", "He3", "HeDest"):
                    y[k] *= v["x"]
            Bh = pt["br"][v["br"]]
            res_cache = {}

            def passes(mG):
                tau = lifetime_s(m, mG)
                r = run_bbn(tau, nX0, Bh, y, TAU_MESON)
                res_cache[mG] = (tau, r)
                return ok(r, ref)
            # scan, then bisect the ceiling
            grid = np.geomspace(0.1, min(m * 0.5, 2000.0), 40)
            flags = [passes(g) for g in grid]
            if all(flags):
                ceil = float(grid[-1])
            elif not flags[0]:
                ceil = None
            else:
                i = flags.index(False); lo, hi = grid[i - 1], grid[i]
                for _ in range(25):
                    mid = math.sqrt(lo * hi)
                    if passes(mid): lo = mid
                    else: hi = mid
                ceil = float(lo)
            binding = failing(res_cache[hi][1], ref) if (ceil is not None and not all(flags)) else []
            tau_ceil = lifetime_s(m, ceil) if ceil else None
            # doc 84 window under the new ceiling: T_R,max for DM
            scan = [r for r in p84["scan"] if r["ok_ntp"] and r["TR_for_DM"] and (ceil is None or r["mG"] <= ceil)]
            TRmax = max((r["TR_for_DM"] for r in scan), default=None)
            mG_TR = max(scan, key=lambda r: r["TR_for_DM"])["mG"] if scan else None
            r84 = run_bbn(lifetime_s(m, p84["mG_max_allowed"]), nX0, Bh, y, TAU_MESON)
            row["variants"][vn] = dict(yields=y, Bh=Bh, mG_ceiling=ceil, binding=binding, tau_ceiling_s=tau_ceil,
                                       TR_max_DM=TRmax, mG_at_TR_max=mG_TR,
                                       at_doc84_ceiling=dict(mG=p84["mG_max_allowed"],
                                                             tau=lifetime_s(m, p84["mG_max_allowed"]), res=r84,
                                                             dDH=r84["DH"] / ref["DH"] - 1, dYp=r84["Yp"] - ref["Yp"]),
                                       scan=[dict(mG=g, tau=res_cache[g][0], **res_cache[g][1]) for g in grid])
            print(t, vn, "Bh=%.2e HeDest/ev=%.2f n/ev=%.2f D/ev=%.2f" % (Bh, y["HeDest"], y["n"], y["D"]),
                  binding, "ceiling m_G=%s GeV tau=%s s (doc84 %.1f GeV) TRmax=%.3g" % (
                      ceil and round(ceil, 2), tau_ceil and round(tau_ceil, 1), p84["mG_max_allowed"], TRmax or 0),
                  "at doc84 ceiling dD/H=%+.3f dYp=%+.5f" % (row["variants"][vn]["at_doc84_ceiling"]["dDH"],
                                                             row["variants"][vn]["at_doc84_ceiling"]["dYp"]), flush=True)
        # combined ceiling: hadronic (this doc) and our CBBN lifetime limit (doc 86, conservative); EM photo-
        # dissociation only starts at t = 4.7e4 s, beyond every combined ceiling found here (checked below)
        tcb = cb[t]["tau_limit_s_conservative"]; mG_cb = p84["mG_max_allowed"] * math.sqrt(tcb / lifetime_s(m, p84["mG_max_allowed"]))
        row["cbbn_doc86"] = dict(tau_limit_s=tcb, mG_limit=mG_cb)
        r0 = p84["scan"][0]
        mG_ntp = 0.120 * r0["mG"] / r0["omega_ntp"]          # Omega_NTP = 0.120 (doc 84, Omega_NTP linear in m_G)
        row["ntp_doc84_mG_limit"] = mG_ntp
        grid = [(r["mG"], r["TR_for_DM"]) for r in p84["scan"] if r["TR_for_DM"]]

        def tr_at(x):
            for (a, ta), (b, tb) in zip(grid, grid[1:]):
                if a <= x <= b:
                    w = math.log(x / a) / math.log(b / a)
                    return math.exp((1 - w) * math.log(ta) + w * math.log(tb))
            return None

        for vn, v in row["variants"].items():
            lims = dict(hadronic=v["mG_ceiling"] or 1e9, CBBN=mG_cb, Omega_NTP=mG_ntp)
            sb = min(lims, key=lims.get); c = lims[sb]
            cand = [(g, T) for g, T in grid if g <= c] + ([(c, tr_at(0.999 * c))] if tr_at(0.999 * c) else [])
            best = max(cand, key=lambda z: z[1])
            v["combined"] = dict(mG_ceiling=c, tau_s=lifetime_s(m, c), set_by=sb, TR_max_DM=best[1], mG_at_TR_max=best[0],
                                 below_em_onset=lifetime_s(m, c) < 0.1 * out["em_threshold_keV_s"][1])
            print("   ", vn, "combined ceiling %.1f GeV tau %.0f s (%s) TRmax %.3g at mG %.1f" % (c, v["combined"]["tau_s"], sb, best[1], best[0]))
        row["doc84"] = dict(mG_max=p84["mG_max_allowed"], TR_max=p84["TR_max_DM"], mG_at_TR_max=p84["mG_at_TR_max"])
        out["points"].append(row)
    json.dump(out, open(os.path.join(HERE, "results_inj87.json"), "w"), indent=1)
