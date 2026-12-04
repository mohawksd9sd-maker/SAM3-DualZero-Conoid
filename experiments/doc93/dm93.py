"""Doc 93: the gravitino mass in SAM-3 and the gravitino dark-matter / BBN test.  Framework / questions: Shawn Dykes.
 A  m_3/2 from the structure: M_1/2 = k F / M_med  and  m_3/2 = F/(sqrt3 Mbar_P)  =>  m_3/2 = (M_1/2/k) (M_med/(sqrt3 Mbar_P)).
    What SAM-3 fixes: M_1/2 (doc 83/92), Lambda (doc 83).  What it does not: k, M_med.  Bounds: M_med >= Lambda [A1: the soft
    terms are a boundary condition AT Lambda, so they must be generated at or above it], k <= 4 pi [A2: NDA perturbativity],
    loop-level (gauge) mediation excluded by M_med >= Lambda (m_3/2 > m_NLSP).
 B  the route-4 delta = 0 point (doc 92) and its threshold / A-normalisation variants: NLSP yield from micrOMEGAs, lifetime,
    Omega_NTP, our hadronic BBN network (doc 87 machinery; bino: B~ -> Z G~, Z -> q qbar boosted, PYTHIA yields), thermal
    production (doc 84 collision term, one-loop couplings), T_R window, free streaming of the NTP gravitinos.
 C  the five stau-NLSP benchmarks: doc 84/87 windows against the part A range."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
for d in ("doc92", "doc87", "doc84", "doc81"):
    sys.path.insert(0, os.path.join(EXP, d))
import inj87 as IJ        # noqa: E402
import grav84 as GV       # noqa: E402
sys.path.insert(0, os.path.join(EXP, "doc77"))
from bbn77 import bound, UU_1TEV          # noqa: E402  [R] KKMT u-ubar curve, M = 1 TeV (by eye, doc 77)
LYA = ([1.0, 2.0, 3.0, 4.0, 5.47], [0.16, 0.35, 0.50, 0.67, 1.0])   # [I] f_WDM,max(m_WDM) 2 sigma, Sherwood-Relics CWDM (PRD 2025, 10.1103/4k29-h99l)


def wdm_equivalent(v0, f, omega=0.120):
    """thermal-relic mass with the same mean present velocity <p>/m = 3.15 T/m, T = T_nu0 (omega f 94.13 eV / m)^(1/3)  [C: mean-velocity matching]"""
    Tnu = 1.676e-4   # eV
    lo, hi = 1e-3, 1e3
    for _ in range(100):
        m = math.sqrt(lo * hi)
        v = 3.15 * Tnu * (omega * f * 94.13 / (m * 1e3)) ** (1 / 3) / (m * 1e3)
        if v > v0: lo = m
        else: hi = m
    return math.sqrt(lo * hi)


def lya_fmax(m_keV):
    if m_keV <= LYA[0][0]:
        return LYA[1][0] * m_keV
    return float(np.interp(m_keV, LYA[0], LYA[1]))


def cited_ceiling(m, Y):
    """largest m32 with Bh m Y <= KKMT(uubar, 1 TeV) bound(tau)  [R/C]"""
    lo, hi = 0.05, 0.98 * m
    if bh_bino(m, lo)[0] * m * Y > bound(UU_1TEV, tau_bino(m, lo)):
        return None
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if bh_bino(m, mid)[0] * m * Y <= bound(UU_1TEV, tau_bino(m, mid)): lo = mid
        else: hi = mid
    return lo
MPBAR, HBAR = 2.435e18, 6.582e-25
SW2, BRZH = 0.2312, 0.6991          # sin^2 theta_W, BR(Z -> hadrons)  [I, PDG]
MZ = 91.1876
ALPHA = 1 / 128.0
OMEGA_DM = 0.120
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
LAM = D83["r2_0.5_0"]["Lambda"]; GU = 0.6845


# ---------------------------------------------------------------- A
def m32(M12, k=1.0, Mmed=LAM):
    return M12 / k * Mmed / (math.sqrt(3) * MPBAR)


def gmsb_m32(M12, N=1, Mmess=LAM):
    a = GU ** 2 / (4 * math.pi)
    F_over_M = M12 * 4 * math.pi / (a * N)
    return F_over_M * Mmess / (math.sqrt(3) * MPBAR)


def amsb_gaugino(m32_, b=(33 / 5, 1, -3), g=GU):
    return [bi * g * g / (16 * math.pi ** 2) * m32_ for bi in b]


# ---------------------------------------------------------------- lifetimes
def width_bino(m, mG):
    x, y = mG / m, MZ / m
    G0 = m ** 5 / (48 * math.pi * mG ** 2 * MPBAR ** 2)
    gam = (1 - SW2) * (1 - x * x) ** 3 * (1 + 3 * x * x)
    z = SW2 * (1 - x * x) ** 3 * (1 + 3 * x * x) * (1 - y * y) ** 4 if m > mG + MZ else 0.0     # [C: m_Z phase-space factor]
    return G0 * gam, G0 * z


def tau_bino(m, mG):
    return HBAR / sum(width_bino(m, mG))


def bh_bino(m, mG):
    """hadronic BR: Z G~ x BR(Z->had) + gamma* G~ -> q qbar G~ (leading log, Q > 2 GeV) [C]"""
    gg, gz = width_bino(m, mG)
    sumq = 3 * (2 * 4 / 9 + 3 / 9)
    gstar = (1 - SW2) * ALPHA / (3 * math.pi) * sumq * (math.log(m * m / 4.0) - 5 / 3)
    return (gz * BRZH + gg * gstar) / (gg + gz), gstar


# ---------------------------------------------------------------- hadronic yields for a boosted Z -> q qbar
def z_yields(py, m, fD=0.30, s=1.0):
    E_Z = (m * m + MZ * MZ) / (2 * m); gam = E_Z / MZ
    PQ = np.array(py["Q"]); i = int(np.argmin(abs(PQ - MZ))); row = py["qq"][i]
    eb = np.array(py["ebins"]); ec = np.sqrt(eb[1:] * eb[:-1])
    mult = row["mult"]; hspec = row["nspec"]
    nfrac = mult["n"] / max(mult["n"] + mult["nbar"], 1e-12)
    HeD = Sn = 0.0
    for Ek, h in zip(ec, hspec):
        if h <= 0:
            continue
        Elab = gam * (Ek + IJ.MN) - IJ.MN
        nd, sv = IJ.cascade_cached(Elab, s)
        HeD += h * nfrac * nd; Sn += h * nfrac * sv
    fT = f3 = (1 - fD) / 2; nn = mult["n"]
    return dict(n=Sn + HeD * (fD + f3), p=mult["p"] + (nn - Sn) + HeD * (fD + fT), D=HeD * fD, T=HeD * fT, He3=HeD * f3,
                HeDest=HeD, pbar=mult["pbar"], nbar=mult["nbar"], pip=mult["pi+"], pim=mult["pi-"], Km=mult["K-"]), gam


# ---------------------------------------------------------------- thermal production with one-loop couplings
B1L = (33 / 5, 1.0, -3.0)
def gM(TR, M12):
    gi = [1 / math.sqrt(1 / GU ** 2 + B1L[i] / (8 * math.pi ** 2) * math.log(LAM / TR)) for i in range(3)]
    M = [M12 * gi[i] ** 2 / GU ** 2 for i in range(3)]
    return [gi[0] * math.sqrt(3 / 5), gi[1], gi[2]], M


def TR_for(target, mG, M12):
    if target <= 0:
        return None
    lo, hi = 1e2, 1e16
    for _ in range(90):
        mid = math.sqrt(lo * hi)
        g, M = gM(mid, M12)
        if GV.omega_tp(mid, mG, g, M) > target: hi = mid
        else: lo = mid
    return math.sqrt(lo * hi)


# ---------------------------------------------------------------- free streaming of decay-produced gravitinos
def free_streaming_mpc(tau_s, m_nlsp, mG, h=0.674, Om=0.315, Or=9.1e-5):
    gs = 10.75 if tau_s > 0.05 else 61.75                 # [C] g_* at T ~ 1 MeV / ~ 50 MeV
    T = (0.301 / (math.sqrt(gs) * tau_s) * 1.22e19 * HBAR) ** 0.5     # GeV, radiation era t = 0.301 M_Pl/(sqrt g* T^2)
    T0 = 2.35e-13
    a_t = T0 / T * (3.91 / gs) ** (1 / 3)
    u_t = (m_nlsp ** 2 - mG ** 2) / (2 * m_nlsp * mG)
    a = np.geomspace(a_t, 1.0, 20000)
    H = np.sqrt(Or * a ** -4 + Om * a ** -3 + (1 - Om - Or))      # in units of H0
    u = u_t * a_t / a; v = u / np.sqrt(1 + u * u)
    lam = np.trapezoid(v / (a * a * H), a) * 2997.9 / h        # comoving Mpc
    return float(lam), u_t, T


if __name__ == "__main__":
    out = dict(A={}, B={}, C={})
    # ---------------- A
    M12_d0 = None
    say("A  Lambda/(sqrt3 Mbar_P) = %.4e" % (LAM / (math.sqrt(3) * MPBAR)))
    for M in (7438.0, 8170.0):
        say("A  M12=%.0f: m32(k=1, Mmed=Lambda) = %.2f GeV ; k=4pi: %.3f GeV ; k=1, Mmed=Mbar_P: %.0f GeV ; GMSB N=1 at Lambda: %.0f GeV, N=5: %.0f GeV" % (
            M, m32(M), m32(M, 4 * math.pi), m32(M, 1, MPBAR), gmsb_m32(M, 1), gmsb_m32(M, 5)))
    out["A"] = dict(Lambda=LAM, ratio=LAM / (math.sqrt(3) * MPBAR), m32_natural_7438=m32(7438.0), m32_min_7438=m32(7438.0, 4 * math.pi),
                    m32_gravity_7438=m32(7438.0, 1, MPBAR), gmsb_N1=gmsb_m32(7438.0, 1), gmsb_N5=gmsb_m32(7438.0, 5),
                    amsb_gaugino_at_13GeV=amsb_gaugino(13.0))
    say("A  anomaly-mediated gaugino masses at m32 = 13 GeV: %s GeV (negligible vs 7.4 TeV)" % ["%.3f" % x for x in amsb_gaugino(13.0)])

    # ---------------- B: delta = 0 point and variants
    import pt92
    from scan81 import relic
    cache = os.path.join(HERE, "results_pts93.json")
    if os.path.exists(cache):
        pts = json.load(open(cache))
    else:
        from multiprocessing import Pool
        DB = pt92.DB
        J = [("base", {}), ("dbqcd+15", {"mb": pt92.MB / (1 + 0.15 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}),
             ("dbqcd-15", {"mb": pt92.MB / (1 - 0.15 * DB["Db_qcd"] / (1 + DB["Delta_b"]))}),
             ("dtau0", {"mtau": pt92.MTAU * (1 + DB["Delta_tau"])}), ("dtau2", {"mtau": pt92.MTAU * (1 + DB["Delta_tau"]) / (1 + 2 * DB["Delta_tau"])}),
             ("A0.5", {"anorm": 0.5}), ("A1.5", {"anorm": 1.5})]
        pt92.HERE = HERE      # write SLHA into doc93/slha
        with Pool(7) as p:
            pts = p.map(pt92.job, J)
        for o in pts:
            r = relic(o["slha"])
            o.update({"relic_" + k: v for k, v in r.items()})
            print(o["name"], o["lsp"], o["chi1"], o["stau1"], r["omega_full"], flush=True)
        json.dump(pts, open(cache, "w"), indent=1, default=float)
    py = json.load(open(os.path.join(EXP, "doc87", "results_pythia87.json")))
    br87 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc87", "results_br87.json")))["points"]}
    inj87 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc87", "results_inj87.json")))["points"]}
    tm = py["tau"]["436.0"]["mult"]; TAUMES = dict(pip=tm["pi+"], pim=tm["pi-"], Km=tm["K-"])
    ref = IJ.sbbn()
    say("B  SBBN reference:", ref)
    VARS = dict(nominal=dict(fD=0.30, s=1.0, x=1.0), conservative=dict(fD=0.60, s=1.3, x=1.0), stress_x10=dict(fD=0.30, s=1.0, x=10.0))
    grid = np.geomspace(0.3, 400.0, 46)
    for o in pts:
        bino = o["lsp"] == "chi1"
        m = o["chi1"] if bino else o["stau1"]
        Om = o["relic_omega_full"]
        Y = Om * GV.RHO_OVER_S / m
        nX0 = Y / IJ.NB_OVER_S
        M12 = o["M12"]
        row = dict(name=o["name"], nlsp="bino" if bino else "stau", m_nlsp=m, omega_nlsp=Om, Y=Y, M12=M12, tanb=o["tanb_MZ"],
                   m32_natural=m32(M12), m32_min=m32(M12, 4 * math.pi), mG_ntp_max=OMEGA_DM * m / Om, variants={})
        for vn, v in VARS.items():
            if bino:
                y, gam = z_yields(py, m, v["fD"], v["s"]); tm_ = dict(pip=0.0, pim=0.0, Km=0.0)
            else:   # stau NLSP: per-event yields and B_h of the nearest-mass doc 87 point (0.75,-0.2), m = 3.81 TeV [C]
                vv = inj87["r2_0.75_-0.2"]["variants"]["nominal" if vn != "conservative" else "conservative"]
                y = dict(vv["yields"]); gam = None; tm_ = TAUMES
            if v["x"] != 1.0:
                for k in ("D", "T", "He3", "HeDest"):
                    y[k] *= v["x"]
            scan = []
            for mG in grid:
                if mG >= 0.98 * m:
                    break
                if bino:
                    tau = tau_bino(m, mG); Bh = bh_bino(m, mG)[0]
                else:
                    tau = IJ.lifetime_s(m, mG); Bh = inj87["r2_0.75_-0.2"]["variants"]["nominal"]["Bh"]
                r = IJ.run_bbn(tau, nX0, Bh, y, tm_)
                f = IJ.failing(r, ref)
                om_ntp = mG * Y / GV.RHO_OVER_S
                scan.append(dict(mG=float(mG), tau=tau, Bh=Bh, dDH=r["DH"] / ref["DH"] - 1, dYp=r["Yp"] - ref["Yp"], He3D=r["He3H"] / r["DH"],
                                 fail=f, omega_ntp=om_ntp))
            okm = [s_["mG"] for s_ in scan if not s_["fail"]]
            # ceiling: largest mG such that all lighter grid points pass
            ceil = None
            for s_ in scan:
                if s_["fail"]:
                    break
                ceil = s_["mG"]
            row["variants"][vn] = dict(yields=y, boost=gam, bbn_ceiling=ceil, tau_at_ceiling=(tau_bino(m, ceil) if bino else IJ.lifetime_s(m, ceil)) if ceil else None,
                                       first_fail=next((s_ for s_ in scan if s_["fail"]), None), scan=scan)
            say("B  %-9s %s m=%.0f Om=%.3g  [%s] BBN ceiling m32 <= %s GeV (tau %s s); first fail: %s" % (
                o["name"], row["nlsp"], m, Om, vn, ceil and round(ceil, 2), ceil and "%.3g" % row["variants"][vn]["tau_at_ceiling"],
                (lambda q: q and "mG=%.1f tau=%.3g dD/H=%+.3f dYp=%+.4f %s" % (q["mG"], q["tau"], q["dDH"], q["dYp"], q["fail"]))(row["variants"][vn]["first_fail"])))
        # combined window and T_R
        cN = row["variants"]["nominal"]["bbn_ceiling"] or 0.0; cC = row["variants"]["conservative"]["bbn_ceiling"] or 0.0
        top = min(cN, row["mG_ntp_max"]); topC = min(cC, row["mG_ntp_max"])
        lo = row["m32_min"]
        row["window_nominal"] = [lo, top] if top > lo else None
        row["window_conservative"] = [lo, topC] if topC > lo else None
        tr = []
        for mG in np.geomspace(lo, max(top, lo * 1.01), 25):
            om_ntp = mG * Y / GV.RHO_OVER_S
            tr.append(dict(mG=float(mG), omega_ntp=om_ntp, TR=TR_for(OMEGA_DM - om_ntp, mG, M12)))
        row["TR_scan"] = tr
        nat = m32(M12)
        row["natural"] = dict(m32=nat, tau=tau_bino(m, nat) if bino else IJ.lifetime_s(m, nat), omega_ntp=nat * Y / GV.RHO_OVER_S,
                              TR=TR_for(OMEGA_DM - nat * Y / GV.RHO_OVER_S, nat, M12), inside_nominal=bool(row["window_nominal"] and nat <= top),
                              inside_conservative=bool(row["window_conservative"] and nat <= topC))
        lam, u, Tdec = free_streaming_mpc(row["natural"]["tau"], m, nat)
        gs_ = 10.75 if row["natural"]["tau"] > 0.05 else 61.75
        v0 = u * 2.35e-13 / Tdec * (3.91 / gs_) ** (1 / 3)
        fn = row["natural"]["omega_ntp"] / OMEGA_DM
        meq = wdm_equivalent(v0, max(fn, 1e-3))
        row["natural"].update(lambda_fs_Mpc=lam, u_at_decay=u, T_decay_GeV=Tdec, f_ntp=fn, v0=v0, m_wdm_equiv_keV=meq, lya_fmax=lya_fmax(meq),
                              lya_ok=fn <= lya_fmax(meq))
        # Lyman-alpha ceiling on m32: f_NTP grows linearly with m32, the equivalent mass is ~independent of m32
        lyc = None
        for mG in np.geomspace(row["m32_min"], 0.98 * m, 200):
            t_ = tau_bino(m, mG) if bino else IJ.lifetime_s(m, mG)
            l_, u_, T_ = free_streaming_mpc(t_, m, mG)
            g_ = 10.75 if t_ > 0.05 else 61.75
            f_ = mG * Y / GV.RHO_OVER_S / OMEGA_DM
            if f_ > 1:
                break
            if f_ > lya_fmax(wdm_equivalent(u_ * 2.35e-13 / T_ * (3.91 / g_) ** (1 / 3), f_)):
                break
            lyc = float(mG)
        row["lya_ceiling"] = lyc
        if bino:
            row["kkmt_ceiling"] = cited_ceiling(m, Y)
            row["kkmt_tau"] = tau_bino(m, row["kkmt_ceiling"]) if row["kkmt_ceiling"] else None
            say("B  %-9s cited KKMT(uubar,1TeV) ceiling: m32 <= %s GeV (tau %s s); natural Bh m Y = %.3g GeV vs bound %.3g" % (
                o["name"], row["kkmt_ceiling"] and round(row["kkmt_ceiling"], 2), row["kkmt_tau"] and "%.3g" % row["kkmt_tau"],
                bh_bino(m, nat)[0] * m * Y, bound(UU_1TEV, row["natural"]["tau"])))
        say("B  %-9s Ly-alpha: v0=%.3g c, m_WDM,eq=%.2f keV, f_NTP=%.2f vs f_max=%.2f -> %s ; Ly-a ceiling m32 <= %s GeV" % (
            o["name"], v0, meq, fn, lya_fmax(meq), "ok" if fn <= lya_fmax(meq) else "FAIL", lyc and round(lyc, 2)))
        if bino:
            row["Bh_natural"], row["gstar_frac"] = bh_bino(m, nat)
        trs = [t["TR"] for t in tr if t["TR"]]
        row["TR_range"] = [min(trs), max(trs)] if trs else None
        say("B  %-9s window m32 in %s GeV (nominal), %s (conservative); natural m32=%.2f tau=%.3g s Om_NTP=%.4f TR=%.3g lambda_FS=%.2f Mpc f_NTP=%.2f; TR range %s" % (
            o["name"], row["window_nominal"] and ["%.2f" % x for x in row["window_nominal"]], row["window_conservative"] and ["%.2f" % x for x in row["window_conservative"]],
            nat, row["natural"]["tau"], row["natural"]["omega_ntp"], row["natural"]["TR"] or 0, lam, row["natural"]["f_ntp"], row["TR_range"] and ["%.3g" % x for x in row["TR_range"]]))
        out["B"][o["name"]] = row

    # ---------------- C: stau benchmarks
    d84 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))["points"]}
    M12b = {"r2_0.5_0": 8170, "r2_0.75_-0.2": 8269, "b2_0.3_-0.6": 8038, "b2_0.8_-0.6": 7720, "b2_0_0": 8543}   # doc 89 table
    # validation of the one-loop thermal-production coupling treatment against doc 84 (full running) at (0.5, 0)
    p = d84["r2_0.5_0"]; rr = [r for r in p["scan"] if r["TR_for_DM"] and r["mG"] > 50][0]
    mine = TR_for(OMEGA_DM - rr["omega_ntp"], rr["mG"], M12b["r2_0.5_0"])
    out["C"]["TR_validation"] = dict(mG=rr["mG"], TR_doc84=rr["TR_for_DM"], TR_oneloop=mine)
    say("C  T_R check at (0.5,0) mG=%.1f: doc 84 %.3g GeV, one-loop here %.3g GeV" % (rr["mG"], rr["TR_for_DM"], mine))
    for t, M in M12b.items():
        q = inj87[t]; cN = q["variants"]["nominal"]["combined"]; cC = q["variants"]["conservative"]["combined"]
        m = d84[t]["m_stau"]; Y = d84[t]["Y_stau"]
        nat, lo = m32(M), m32(M, 4 * math.pi)
        tau_nat = IJ.lifetime_s(m, nat)
        om = nat * Y / GV.RHO_OVER_S
        trn = TR_for(OMEGA_DM - om, nat, M)
        trhi = TR_for(OMEGA_DM - 0.98 * cC["mG_ceiling"] * Y / GV.RHO_OVER_S, 0.98 * cC["mG_ceiling"], M)
        trlo = TR_for(OMEGA_DM - lo * Y / GV.RHO_OVER_S, lo, M)
        out["C"][t] = dict(m_stau=m, M12=M, m32_min=lo, m32_natural=nat, ceiling_nominal=cN["mG_ceiling"], ceiling_conservative=cC["mG_ceiling"],
                           set_by=cC["set_by"], tau_natural=tau_nat, omega_ntp_natural=om, TR_natural=trn, TR_window=[trlo, trhi],
                           window=[lo, cC["mG_ceiling"]])
        say("C  %-13s m_stau=%.0f window m32 in [%.2f, %.1f] GeV (cons., %s); natural %.1f GeV tau=%.3g s Om_NTP=%.4f T_R=%.3g; T_R window %.3g-%.3g GeV" % (
            t, m, lo, cC["mG_ceiling"], cC["set_by"], nat, tau_nat, om, trn, trlo, trhi))
    json.dump(out, open(os.path.join(HERE, "results_dm93.json"), "w"), separators=(",", ":"), default=float)
    open(os.path.join(HERE, "log_dm93.txt"), "w").write("\n".join(LOG) + "\n")
