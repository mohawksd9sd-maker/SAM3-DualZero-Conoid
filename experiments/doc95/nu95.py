"""Doc 95 step 2: the neutrino sector forced by the spectral boundary (framework and questions: Shawn Dykes).
Chain [D]: the M_t result of docs 69-73 uses n = Tr(Y_nu^+ Y_nu)/Tr(Y_u^+ Y_u) = 1 (Pati-Salam, one bidoublet: Y_nu = Y_u at Lambda).
 => y_nu3(Lambda) = y_t(Lambda).  Type-I seesaw then fixes the heaviest right-handed mass from Delta m^2_atm, and, with the full
    matrix Y_nu = Y_u, the whole M_R matrix from the PMNS data (inverse seesaw).  Requiring every Majorana mass to lie below the
    cutoff (M_k <= Lambda) [A] bounds the lightest neutrino mass from below; DESI bounds it from above.
One-loop RGEs [C]; input point = doc 92/94 route-4 delta = 0 SOFTSUSY output at M_S (pt92_base_doc94.slha)."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
K = 16 * math.pi ** 2
LAM = 7.428191e15; MS = 1.16978314e4; MZ = 91.1876
V = 174.10                     # GeV, v/sqrt2 [I]
# NuFIT 6.0 (IC24 with SK-atm) [I: arXiv:2410.05380]
NO = dict(s12=0.308, s23=0.470, s13=0.02215, d=212.0, dm21=7.49e-5, dm3l=2.513e-3)
IO = dict(s12=0.308, s23=0.550, s13=0.02231, d=274.0, dm21=7.49e-5, dm3l=-2.484e-3)
SUM_DESI = 0.0642              # eV, 95 % DESI DR2 + CMB, LCDM [I: arXiv:2503.14744]
# up-quark running masses at M_Z [R: Xing, Zhang, Zhou, PRD 86 (2012) 013013]
MU_MZ, MC_MZ, MT_MZ = 1.27e-3, 0.619, 171.7
CKM = dict(s12=0.22500, s23=0.04182, s13=0.00369, d=1.144)   # [I: PDG 2024]


def slha(path):
    d = {}; blk = None
    for ln in open(path):
        if ln.startswith("Block"):
            blk = ln.split()[1].lower(); continue
        p = ln.split("#")[0].split()
        if blk and p:
            try: d[(blk, tuple(int(x) for x in p[:-1]))] = float(p[-1])
            except ValueError: pass
    return d


def mssm_rhs(t, y, nu_on):
    g1, g2, g3, yt, yb, yta, yn, kap = y          # g1 GUT-normalised
    tn = yn ** 2 if nu_on else 0.0
    d = np.zeros(8)
    d[0] = 33 / 5 * g1 ** 3 / K; d[1] = 1 * g2 ** 3 / K; d[2] = -3 * g3 ** 3 / K
    d[3] = yt * (6 * yt ** 2 + yb ** 2 + tn - 16 / 3 * g3 ** 2 - 3 * g2 ** 2 - 13 / 15 * g1 ** 2) / K
    d[4] = yb * (6 * yb ** 2 + yt ** 2 + yta ** 2 - 16 / 3 * g3 ** 2 - 3 * g2 ** 2 - 7 / 15 * g1 ** 2) / K
    d[5] = yta * (4 * yta ** 2 + 3 * yb ** 2 + tn - 3 * g2 ** 2 - 9 / 5 * g1 ** 2) / K
    d[6] = (yn * (4 * yn ** 2 + 3 * yt ** 2 + yta ** 2 - 3 * g2 ** 2 - 3 / 5 * g1 ** 2) / K) if nu_on else 0.0
    d[7] = kap * (-6 / 5 * g1 ** 2 - 6 * g2 ** 2 + 6 * yt ** 2 + 2 * tn) / K       # Weinberg operator (MSSM), [R: Antusch et al. 2001]
    return d


def rk(f, y, t0, t1, n=4000, **kw):
    h = (t1 - t0) / n; t = t0; y = np.array(y, float)
    for _ in range(n):
        k1 = f(t, y, **kw); k2 = f(t + h / 2, y + h / 2 * k1, **kw); k3 = f(t + h / 2, y + h / 2 * k2, **kw); k4 = f(t + h, y + h * k3, **kw)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    return y


def sm_kappa_factor(g1s, g2s, ytS):
    """kappa(M_Z)/kappa(M_S) in the SM, one loop: 16pi^2 dk/dt = (-3 g2^2 + lam + 2T) k, lam = 2 m_h^2/v^2 (V = lam/4 (H^+H)^2) [R: Antusch et al.]."""
    lam = 2 * 125.2 ** 2 / 246.22 ** 2
    def f(t, y):
        g1, g2, g3, yt, k = y
        d = np.zeros(5)
        d[0] = 41 / 10 * g1 ** 3 / K; d[1] = -19 / 6 * g2 ** 3 / K; d[2] = -7 * g3 ** 3 / K
        d[3] = yt * (4.5 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 20 * g1 ** 2) / K
        d[4] = k * (-3 * g2 ** 2 + lam + 6 * yt ** 2) / K
        return d
    def wrap(t, y): return f(t, y)
    y = rk(lambda t, y: f(t, y), [g1s, g2s, 1.0, ytS, 1.0], math.log(MS), math.log(MZ), 2000)
    return y[4], y


def pmns(p, a1=0.0, a2=0.0):
    s12, s23, s13 = math.sqrt(p["s12"]), math.sqrt(p["s23"]), math.sqrt(p["s13"])
    c12, c23, c13 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2), math.sqrt(1 - s13 ** 2)
    e = np.exp(-1j * math.radians(p["d"]))
    U = np.array([[c12 * c13, s12 * c13, s13 * e],
                  [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                  [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]], complex)
    return U @ np.diag([np.exp(1j * a1), np.exp(1j * a2), 1.0])


def ckm():
    c = CKM; return pmns(dict(s12=c["s12"] ** 2, s23=c["s23"] ** 2, s13=c["s13"] ** 2, d=math.degrees(c["d"])))


def masses(order, mlight):
    p = NO if order == "NO" else IO
    if order == "NO":
        m1 = mlight; m2 = math.sqrt(m1 ** 2 + p["dm21"]); m3 = math.sqrt(m1 ** 2 + p["dm3l"])
    else:
        m3 = mlight; m2 = math.sqrt(m3 ** 2 - p["dm3l"]); m1 = math.sqrt(m2 ** 2 - p["dm21"])
    return np.array([m1, m2, m3]), p


def main():
    S = slha(os.path.join(HERE, "pt92_base_doc94.slha"))
    gp, g2, g3 = S[("gauge", (1,))], S[("gauge", (2,))], S[("gauge", (3,))]
    yt, yb, yta = S[("yu", (3, 3))], S[("yd", (3, 3))], S[("ye", (3, 3))]
    tb = S[("hmix", (2,))]; sb = tb / math.sqrt(1 + tb * tb)
    g1 = gp * math.sqrt(5 / 3)
    tS, tL = math.log(MS), math.log(LAM)
    # 1. up to Lambda without nu_R (to get y_t(Lambda)); then iterate with nu_R between M_R and Lambda
    yL = rk(mssm_rhs, [g1, g2, g3, yt, yb, yta, 0, 1], tS, tL, nu_on=False)
    say("A  one-loop MSSM at Lambda: g1,g2,g3 = %.4f %.4f %.4f ; y_t = %.4f y_b = %.4f y_tau = %.4f ; y_t/g2 = %.4f (spectral boundary sqrt(5/9) = %.4f)" % (
        yL[0], yL[1], yL[2], yL[3], yL[4], yL[5], yL[3] / yL[1], math.sqrt(5 / 9)))
    ytL = yL[3]
    kSM, ySM = sm_kappa_factor(gp, g2, yt * sb)
    m3_target = math.sqrt(NO["dm3l"] + 0.0)     # m1 -> 0 NO
    MR = 1.5e14
    for it in range(30):
        # down from Lambda with y_nu = y_t at Lambda (couplings re-run with nu_R above M_R)
        yL2 = rk(mssm_rhs, list(yL[:6]) + [ytL, 1.0], tL, math.log(MR), nu_on=True)
        yn_MR = yL2[6]
        ylow = rk(mssm_rhs, list(yL2[:6]) + [0.0, 1.0], math.log(MR), tS, nu_on=False)
        eta = ylow[7] * kSM                       # kappa(M_Z)/kappa(M_R)
        MRn = yn_MR ** 2 * (V * sb) ** 2 * eta / (m3_target * 1e-9)
        if abs(MRn / MR - 1) < 1e-7: break
        MR = MRn
    MR = MRn
    MR_spec = MR * (math.sqrt(5 / 9) * yL[1] / ytL) ** 2        # y_nu(Lambda) from the spectral boundary instead of the data-run y_t (approx. scaling)
    say("A  variant: y_nu3(Lambda) = sqrt(5/9) g2(Lambda) = %.4f (spectral boundary) => M_R3 ~ %.3e GeV" % (math.sqrt(5 / 9) * yL[1], MR_spec))
    say("A  trace-level (third generation) seesaw: y_nu3(M_R) = %.4f, RG factor kappa(M_Z)/kappa(M_R) = %.4f, m3 = %.4f eV (NO, m1=0)  =>  M_R3 = %.4e GeV = Lambda/%.1f" % (
        yn_MR, eta, m3_target, MR, LAM / MR))
    # sensitivity: m3 band (NO, m1 up to the DESI ceiling)
    def sumNO(m1): m, _ = masses("NO", m1); return m.sum()
    lo, hi = 0.0, 0.05
    for _ in range(80):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if sumNO(mid) < SUM_DESI else (lo, mid)
    m1max = lo; m3max = masses("NO", m1max)[0][2]
    say("A  DESI DR2 Sigma m_nu < %.4f eV => NO: m1 < %.4f eV, m3 in [%.4f, %.4f]; IO excluded at 95%% (Sigma_min(IO) = %.4f)" % (
        SUM_DESI, m1max, m3_target, m3max, masses("IO", 0.0)[0].sum()))
    MR_band = [MR * m3_target / m3max, MR]
    # 2. three generations: Y_nu = Y_u (matrix), ratios at M_R
    def ratio_run():
        # SM M_Z -> M_S: d ln(y_c/y_t) = -(3/2)(y_t^2 - y_b^2)/K ; MSSM M_S -> M_R: -(3 y_t^2 + y_b^2)/K ; nu part Lambda->M_R handled below
        # SM leg: integrate with ySM trajectory approximations (y_t SM falling from ~0.94 at M_Z to y_t(M_S))
        ytZ = 0.9369   # SM MS-bar y_t(M_Z) from m_t(M_Z)=171.7 [R]
        I_sm = 1.5 * ((ytZ ** 2 + (yt * sb) ** 2) / 2) * (tS - math.log(MZ)) / K
        # MSSM leg M_S -> M_R (no nu): integrate numerically
        n = 2000; y = np.array([g1, g2, g3, yt, yb, yta, 0, 1.0]); t = tS; h = (math.log(MR) - tS) / n; I = 0.0
        for _ in range(n):
            I += (3 * y[3] ** 2 + y[4] ** 2) * h / K
            y = rk(mssm_rhs, y, t, t + h, 1, nu_on=False); t += h
        return math.exp(-I_sm - I)
    rr = ratio_run()
    # nu ratios run between Lambda and M_R relative to the u ratios: y_nu,i/y_nu3 = (y_u,i/y_t)(Lambda) * exp(+int 3 y_nu3^2) ...
    # (y_u,i/y_t)(Lambda) = (y_u,i/y_t)(M_R) * exp(-int_{M_R}^{Lambda}(3y_t^2+y_b^2)) ; nu: y_nu,i/y_nu3 (M_R) = that * exp(+int_{M_R}^{Lambda} 3 y_nu3^2 + (y_tau-stuff ~0))
    n = 2000; y = np.array(list(yL[:6]) + [ytL, 1.0]); t = tL; h = (math.log(MR) - tL) / n; Iu = 0.0; In = 0.0
    for _ in range(n):
        Iu += (3 * y[3] ** 2 + y[4] ** 2) * (-h) / K; In += 3 * y[6] ** 2 * (-h) / K
        y = rk(mssm_rhs, y, t, t + h, 1, nu_on=True); t += h
    ru_MR = np.array([MU_MZ / MT_MZ, MC_MZ / MT_MZ, 1.0]) * rr * np.array([1, 1, 1 / rr])  # y_u,i/y_t at M_R (no nu)
    rn_MR = ru_MR * np.exp(-Iu + In); rn_MR[2] = 1.0
    yn = yn_MR * rn_MR
    say("A  Y_nu = Y_u eigenvalues at M_R: %s (ratios u/t at M_R %.3e, c/t %.3e)" % (np.array2string(yn, precision=4), ru_MR[0], ru_MR[1]))
    vu = V * sb
    def MR_matrix(order, mlight, a1, a2, VL, d=None):
        m, p = masses(order, mlight)
        if d is not None: p = dict(p, d=d)
        U = pmns(p, a1, a2)
        mnu = (U @ np.diag(m) @ U.T) * 1e-9 / eta             # GeV, at M_R
        Y = VL.conj().T @ np.diag(yn)
        Mr = vu ** 2 * Y.T @ np.linalg.inv(mnu) @ Y
        Uu, sv, _ = np.linalg.svd(Mr)
        dg = np.diag(Uu.conj().T @ Mr @ Uu.conj())
        UT = Uu @ np.diag(np.exp(1j * np.angle(dg) / 2))          # Takagi: Mr = UT diag(sv) UT^T
        Yp = Y @ UT.conj()                                          # Dirac Yukawa in the N_R mass basis
        logs = np.log(LAM / np.clip(sv, MS, None)) * (sv < LAM)
        YLY = (Yp * logs) @ Yp.conj().T
        mbb = abs(np.sum(U[0, :] ** 2 * m))
        LFV.append(YLY)
        return np.sort(sv), mbb
    mL2, mnR2, mHu2, A2 = 8188.862 ** 2, 7768.637 ** 2, 6.705747e7, 8226.772 ** 2   # doc 92 point boundary values; m_nuR = m_eR [A], A_nu = A_t [A]
    X = (mL2 + mnR2 + mHu2 + A2) / (8 * math.pi ** 2)
    alpha, GF, mS = 1 / 137.036, 1.1663787e-5, 9380.0
    BRF = alpha ** 3 / (GF ** 2 * mS ** 8) * tb ** 2          # BR = BRF |dm2_ij|^2 BR(l_i -> l_j nu nu) [R: Hisano et al. mass-insertion estimate, factor ~3]
    LFV = []
    rng = np.random.default_rng(95)
    res = {}
    for basis, VL in (("VL=1", np.eye(3)), ("VL=CKM", ckm())):
        for order in ("NO", "IO"):
            grid = np.logspace(-6, math.log10(0.03), 61)
            rows = []
            for ml in grid:
                best = None; allowed = 0; mbbs = []; M1s = []; brs = []
                for _ in range(400):
                    a1, a2 = rng.uniform(0, 2 * math.pi, 2); d = rng.uniform(0, 360)
                    sv, mbb = MR_matrix(order, ml, a1, a2, VL, d)
                    if best is None or sv[2] < best: best = sv[2]
                    if sv[2] <= LAM:
                        allowed += 1; mbbs.append(mbb); M1s.append(sv[0])
                        YLY = LFV[-1]
                        brs.append([BRF * (X * abs(YLY[1, 0])) ** 2, BRF * 0.1739 * (X * abs(YLY[2, 1])) ** 2])
                rows.append(dict(mlight=ml, minM3=best, frac_allowed=allowed / 400, mbb=[min(mbbs), max(mbbs)] if mbbs else None,
                                 M1=[min(M1s), max(M1s)] if M1s else None,
                                 br_mueg=[min(b[0] for b in brs), float(np.median([b[0] for b in brs])), max(b[0] for b in brs)] if brs else None,
                                 br_taumug=[min(b[1] for b in brs), max(b[1] for b in brs)] if brs else None))
            ok = [r for r in rows if r["frac_allowed"] > 0]
            mlo = ok[0]["mlight"] if ok else None
            res[basis + "_" + order] = dict(rows=rows, mlight_min=mlo)
            say("A  %-7s %s: smallest heaviest-M_R over phases at m_light=1e-6: %.2e GeV ; M_k <= Lambda needs m_light >= %s eV" % (
                basis, order, rows[0]["minM3"], "%.2e" % mlo if mlo else "none in range"))
    # predictions inside the allowed window (NO, m_light in [mlo, m1max])
    pred = {}
    for basis in ("VL=1", "VL=CKM"):
        r = res[basis + "_NO"]
        win = [x for x in r["rows"] if x["frac_allowed"] > 0 and x["mlight"] <= m1max]
        if win:
            mb = [x["mbb"] for x in win]; M1 = [x["M1"] for x in win]
            bm = [x["br_mueg"] for x in win]; bt = [x["br_taumug"] for x in win]
            pred[basis] = dict(br_mueg=[min(a[0] for a in bm), float(np.median([a[1] for a in bm])), max(a[2] for a in bm)], br_taumug=[min(a[0] for a in bt), max(a[1] for a in bt)],
                               frac_mueg_excluded=None,
                               m1=[win[0]["mlight"], m1max], mbb_meV=[1e3 * min(a for a, b in mb), 1e3 * max(b for a, b in mb)],
                               M1=[min(a for a, b in M1), max(b for a, b in M1)], sum=[sumNO(win[0]["mlight"]), SUM_DESI])
            say("A  %-7s NO window: m1 in [%.2e, %.4f] eV ; Sigma m_nu in [%.4f, %.4f] ; m_bb in [%.2f, %.2f] meV ; lightest M_R in [%.1e, %.1e] GeV" % (
                basis, pred[basis]["m1"][0], m1max, pred[basis]["sum"][0], SUM_DESI, *pred[basis]["mbb_meV"], *pred[basis]["M1"]))
            say("A  %-7s NO window LFV (N_R-mass-basis logs): BR(mu->e gamma) in [%.1e, %.1e], median over phases %.1e (MEG II 2025 < 1.5e-13) ; BR(tau->mu gamma) up to %.1e" % (
                basis, pred[basis]["br_mueg"][0], pred[basis]["br_mueg"][2], pred[basis]["br_mueg"][1], pred[basis]["br_taumug"][1]))
    # 3. LFV from Lambda -> M_R running (mass insertion) [R: Hisano-Nomura-type estimate, factor ~3]
    mL2, mnR2, mHu2, A2 = 8188.862 ** 2, 7768.637 ** 2, 6.705747e7, 8226.772 ** 2   # doc 92 point boundary values; m_nuR = m_eR [A], A_nu = A_t [A]
    X = (mL2 + mnR2 + mHu2 + A2) / (8 * math.pi ** 2)
    Lg = math.log(LAM / MR)
    alpha, GF, mS = 1 / 137.036, 1.1663787e-5, 9380.0
    lfv = {}
    for basis, VL in (("VL=1", np.eye(3)), ("VL=CKM", ckm())):
        Y = VL.conj().T @ np.diag(yn)
        YY = Y @ Y.conj().T
        for (i, j, br, lab) in ((1, 0, 1.0, "mu->e gamma"), (2, 1, 0.1739, "tau->mu gamma"), (2, 0, 0.1782, "tau->e gamma")):
            dm2 = X * abs(YY[i, j]) * Lg
            B = alpha ** 3 / (GF ** 2 * mS ** 8) * dm2 ** 2 * tb ** 2 * br
            lfv[basis + " " + lab] = B
        say("A  LFV %-7s: BR(mu->e gamma) = %.1e (MEG II 2025 < 1.5e-13) ; BR(tau->mu gamma) = %.1e ; BR(tau->e gamma) = %.1e (Belle II reach ~1e-9)" % (
            basis, lfv[basis + " mu->e gamma"], lfv[basis + " tau->mu gamma"], lfv[basis + " tau->e gamma"]))
    # 4. lepton-flavour-generic large mixing (PMNS-like Y_nu, NOT the PS case) for comparison
    Y = pmns(NO) @ np.diag(yn[::-1] * 0 + np.array([0, 0, yn[2]]))
    YY = Y @ Y.conj().T
    B_pm = alpha ** 3 / (GF ** 2 * mS ** 8) * (X * abs(YY[1, 0]) * Lg) ** 2 * tb ** 2
    say("A  for contrast, a PMNS-like Y_nu (not Pati-Salam) would give BR(mu->e gamma) = %.1e" % B_pm)
    out = dict(couplings_Lambda=dict(g=yL[:3].tolist(), yt=ytL, yb=yL[4], ytau=yL[5], yt_over_g2=ytL / yL[1]), yn_MR=yn_MR, eta=eta,
               MR3=MR, MR3_spec=MR_spec, MR3_band=MR_band, Lambda_over_MR3=LAM / MR, m1max_DESI=m1max, m3_range=[m3_target, m3max], yn=yn.tolist(),
               scan={k: dict(mlight_min=v["mlight_min"], rows=v["rows"]) for k, v in res.items()}, window=pred, lfv=lfv, lfv_pmns_contrast=B_pm,
               inputs=dict(NO=NO, IO=IO, SUM_DESI=SUM_DESI, tanb=tb))
    json.dump(out, open(os.path.join(HERE, "results_nu95.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log_nu95.txt"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
