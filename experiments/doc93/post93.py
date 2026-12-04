"""Doc 93 part D: freeze-in from decays of thermal superpartners (X -> SM + G~, goldstino width), the cited-curve
(KKMT) lifetime cut for the bino NLSP, validity of the thermal-production formula, and the combined windows.
Framework / questions: Shawn Dykes."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc76")); sys.path.insert(0, HERE)
from softsusy_2loop import parse_slha   # noqa: E402
import dm93 as DM                        # noqa: E402
MPL, MPBAR, GSTAR = 1.221e19, 2.435e18, 228.75
DOF = {1000021: 16}                      # gluino; squarks/sleptons complex scalars x colour; neutralinos/charginos
for pdg in list(range(1000001, 1000007)) + list(range(2000001, 2000007)):
    DOF[pdg] = 6
for pdg in (1000011, 1000013, 1000015, 2000011, 2000013, 2000015):
    DOF[pdg] = 2
for pdg in (1000012, 1000014, 1000016):
    DOF[pdg] = 2
for pdg in (1000022, 1000023, 1000025, 1000035):
    DOF[pdg] = 2
for pdg in (1000024, 1000037):
    DOF[pdg] = 4
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def omega_fi_coeff(masses, skip):
    """Omega_FI h^2 * m32 [GeV]: sum_i (135 g_i / (8 pi^3 1.66 g*^1.5)) M_Pl Gamma_i / m_i^2 * m32 / (rho_c/s h^-2),
    Gamma_i = m_i^5/(48 pi m32^2 Mbar_P^2)  (T_R >> m_i; heavier states decaying to the NLSP do not add, they are
    counted by the decays to G~ directly) [freeze-in formula: Hall et al. 0911.1120 [R]; widths: goldstino [D, doc 84]]"""
    c = 0.0
    for pdg, m in masses.items():
        if pdg in skip or pdg not in DOF:
            continue
        G1 = m ** 5 / (48 * math.pi * MPBAR ** 2)          # Gamma * m32^2
        Y1 = 135 * DOF[pdg] / (8 * math.pi ** 3 * 1.66 * GSTAR ** 1.5) * MPL * G1 / m ** 2   # Y * m32^2
        c += Y1 / DM.GV.RHO_OVER_S                          # Omega * m32
    return c


if __name__ == "__main__":
    R = json.load(open(os.path.join(HERE, "results_dm93.json")))
    P = {o["name"]: o for o in json.load(open(os.path.join(HERE, "results_pts93.json")))}
    out = dict(B={}, C={})
    for n, row in R["B"].items():
        b = parse_slha(open(P[n]["slha"]).read())["MASS"]
        masses = {k[0]: abs(v) for k, v in b.items() if k[0] > 1000000}
        nlsp = 1000022 if row["nlsp"] == "bino" else 1000015
        cfi = omega_fi_coeff(masses, {nlsp})
        mgl = masses[1000021]
        m = row["m_nlsp"]; Y = row["Y"]
        fi_floor = cfi / DM.OMEGA_DM
        # cited KKMT u-ubar curve starts at tau = 0.1 s and is already violated there for the bino (Bh m Y > 1e-8 GeV): cut tau < 0.1 s
        if row["nlsp"] == "bino":
            lo, hi = 0.05, 100.0
            for _ in range(60):
                mid = math.sqrt(lo * hi)
                if DM.tau_bino(m, mid) < 0.1: lo = mid
                else: hi = mid
            kk = lo; bhmy = DM.bh_bino(m, kk)[0] * m * Y
        else:
            kk, bhmy = None, None
        nat = row["natural"]["m32"]
        om_nat = row["natural"]["omega_ntp"] + cfi / nat
        tr_nat = DM.TR_for(DM.OMEGA_DM - om_nat, nat, row["M12"])
        bbnN = row["variants"]["nominal"]["bbn_ceiling"]; bbnC = row["variants"]["conservative"]["bbn_ceiling"]
        top_own = min(x for x in (bbnN, row["mG_ntp_max"], row["lya_ceiling"] or 1e9) if x)
        top_cons = min(x for x in (bbnC, row["mG_ntp_max"], row["lya_ceiling"] or 1e9, kk or 1e9) if x)
        lo_w = max(row["m32_min"], fi_floor)
        out["B"][n] = dict(nlsp=row["nlsp"], m_nlsp=m, omega_fi_times_m32=cfi, m32_floor_freezein=fi_floor, m_gluino=mgl,
                           kkmt_tau01_m32=kk, kkmt_BhmY=bhmy, natural_m32=nat, natural_omega_ntp_plus_fi=om_nat, natural_TR=tr_nat,
                           window_own=[lo_w, top_own] if top_own > lo_w else None,
                           window_conservative=[lo_w, top_cons] if top_cons > lo_w else None,
                           natural_in_own=lo_w <= nat <= top_own, natural_in_conservative=lo_w <= nat <= top_cons,
                           TP_formula_valid_at_natural=(tr_nat or 0) > 3 * mgl)
        say("D  %-9s %s m=%.0f  Omega_FI = %.3f GeV/m32 -> m32 >= %.2f GeV (if T_R >> m_sparticle); KKMT tau<0.1s -> m32 <= %s; window own %s, conservative %s; natural %.2f in own=%s cons=%s, T_R(nat, incl. FI)=%s (m_gluino %.0f)" % (
            n, row["nlsp"], m, cfi, fi_floor, kk and round(kk, 2),
            out["B"][n]["window_own"] and ["%.2f" % x for x in out["B"][n]["window_own"]],
            out["B"][n]["window_conservative"] and ["%.2f" % x for x in out["B"][n]["window_conservative"]],
            nat, out["B"][n]["natural_in_own"], out["B"][n]["natural_in_conservative"], tr_nat and "%.3g" % tr_nat, mgl))
    # stau benchmarks: freeze-in coefficient scaled from the delta = 0 base spectrum by (M12/7438)^3 [C]
    cb = out["B"]["base"]["omega_fi_times_m32"]
    for t, c in R["C"].items():
        if not isinstance(c, dict) or "m_stau" not in c:
            continue
        cfi = cb * (c["M12"] / 7438.0) ** 3
        floor = cfi / DM.OMEGA_DM
        out["C"][t] = dict(omega_fi_times_m32=cfi, m32_floor_freezein=floor, window=[max(c["m32_min"], floor), c["ceiling_conservative"]],
                           natural=c["m32_natural"], natural_in=max(c["m32_min"], floor) <= c["m32_natural"] <= c["ceiling_conservative"])
        say("D  %-13s Omega_FI ~ %.3f GeV/m32 -> m32 >= %.2f; window [%.2f, %.1f] GeV; natural %.1f inside=%s" % (
            t, cfi, floor, out["C"][t]["window"][0], out["C"][t]["window"][1], c["m32_natural"], out["C"][t]["natural_in"]))
    json.dump(out, open(os.path.join(HERE, "results_post93.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "log_post93.txt"), "w").write("\n".join(LOG) + "\n")
