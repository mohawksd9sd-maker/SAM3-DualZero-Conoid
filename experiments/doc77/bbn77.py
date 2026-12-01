"""Doc 77 items (c)-(d): stau L-R mixing / physical stau mass, and hadronic-BBN check of the long-lived stau NLSP
(gravitino LSP route of doc 76).  Framework and question: Shawn Dykes.  Code: Grok Bot.

(c) physical stau_1 from SOFTSUSY 4.1.13 Block MASS (L-R mixing + loop corrections), ratio to the unmixed
    min(m_L3, m_E3) at the same run; applied to doc 76's m_stau.  Neutralino_1 (bino) from the same run.
(d) Hadronic BBN.  Two channels:
    (i)  4-body stau -> tau G q qbar: BR read BY EYE from Steffen, JCAP 0609:001 (hep-ph/0605306) Fig. 5
         (m_qq>2 GeV cut, m_bino = 1.1 m_stau; envelope for m_G << m_stau).  Reading error ~ +/-30 %.
         Hadronic energy E_had taken in [0.1, 0.5] m_stau [C].  Injection compared with Kawasaki-Kohri-Moroi-Takaesu,
         PRD 97 (2018) 023502 (arXiv:1709.01211) Fig. 12 (u ubar), m_X = 1 TeV curve, read BY EYE (+/-0.3 dex).
    (ii) mesons from tau decay (n/p conversion, tau_X < ~100 s): KKMT Fig. 13 (tau+ tau-) 1 TeV curve, by eye.
         One stau decay = one tau of energy ~ m/2 = half of an X -> tau tau decay with M = m, so (m Y/2) is compared.
Verdicts: ratio = injection / bound;  < 0.1 pass, 0.1-1 marginal, > 1 excluded.  This is an order-of-magnitude
check, not a recast: by-eye digitisation and the bino mass difference (ours 1.06-4.4 x m_stau, Steffen 1.1 x) matter."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
from gravitino76 import lifetime_s, yield_stau, KAPPA  # noqa: E402

# Steffen Fig. 5 envelope (m_G <~ 0.1 TeV), by eye: m_stau [TeV] -> BR
BR_TAB = ([0.5, 1.0, 2.0, 3.0, 5.0, 10.0], [1.0e-3, 2.0e-3, 3.3e-3, 4.3e-3, 6.0e-3, 8.0e-3])
# KKMT u ubar, m_X = 1 TeV, by eye: log10(tau/s) -> log10(m_X Y_X / GeV) bound
UU_1TEV = ([-1.0, -0.5, 0.0, 1.0, 1.70, 1.76, 2.0, 2.5, 3.0, 4.0],
           [-8.0, -9.0, -9.3, -9.55, -9.6, -11.7, -12.4, -13.3, -13.7, -14.1])
# KKMT tau+tau-, M = 1 TeV, by eye
TT_1TEV = ([-1.0, 0.0, 1.0, 1.5, 1.8, 2.0, 3.0], [-5.0, -5.5, -6.0, -6.6, -7.4, -8.0, -9.4])


def br_had(m_gev):
    return float(np.exp(np.interp(np.log(m_gev / 1e3), np.log(BR_TAB[0]), np.log(BR_TAB[1]))))


def bound(tab, tau):
    lt = math.log10(tau)
    if lt < tab[0][0]:
        return 10 ** tab[1][0]  # weaker than the first point; use it (conservative)
    return 10 ** float(np.interp(lt, tab[0], tab[1]))


def verdict(r):
    return "pass" if r < 0.1 else ("marginal" if r < 1 else "EXCLUDED")


if __name__ == "__main__":
    g76 = {r["tag"]: r for r in json.load(open(os.path.join(HERE, "..", "doc76", "results_gravitino76.json")))}
    ss = {r["tag"]: r for r in json.load(open(os.path.join(HERE, "results_ss77.json")))}
    r77 = json.load(open(os.path.join(HERE, "results_rerun77.json")))
    out = []
    for tag, g in g76.items():
        s = ss[tag]["ewsb2"]; mat = ss[tag]["stau_tree_matrix"]
        f_phys = s["stau1"] / mat["m_noMix"]; f_tree = mat["m1"] / mat["m_noMix"]
        m = g["m_stau"] * f_phys
        row = dict(tag=tag, m_stau_doc76=g["m_stau"], f_mixing_tree=f_tree, f_physical=f_phys, theta_LR=mat["theta"],
                   m_stau=m, m_chi1_over_m_stau=s["chi1"] / s["stau1"], stau_LSP=s["stau1"] < s["chi1"],
                   br_had=br_had(m), cases=[])
        # SMDR-matched exact unification gives a different M_S (and Lambda): rescale spectrum and benchmark m_G
        rv, rs = r77[tag]["v4_ewsb2"]["res"], r77[tag]["smdr_ewsb2"]["res"]
        sc = rs["M_S"] / rv["M_S"]; m_smdr = m * sc
        row["smdr_MS_ratio"] = sc; row["m_stau_smdr"] = m_smdr
        m_keep = m
        for lab, mG, mm in (("benchmark", g["mG_analogy"], m_keep), ("mG=100", 100.0, m_keep),
                            ("SMDR benchmark", g["mG_analogy"] * sc * rs["Lambda"] / rv["Lambda"], m_smdr)):
            m = mm
            tau = lifetime_s(m, mG)
            for k in KAPPA:
                Y = yield_stau(m, k)
                inj_had = [x * m * br_had(m) * Y for x in (0.1, 0.5)]
                r_had = [x / bound(UU_1TEV, tau) for x in inj_had]
                r_tau = 0.5 * m * Y / bound(TT_1TEV, tau)
                row["cases"].append(dict(mG=lab, m_G=mG, tau_s=tau, kappa=k, Y=Y, inj_had=inj_had,
                                         bound_had=bound(UU_1TEV, tau), ratio_had=r_had, ratio_taumeson=r_tau,
                                         verdict_had=[verdict(x) for x in r_had], verdict_taumeson=verdict(r_tau)))
        m = m_keep
        # largest m_G (=> longest tau) with hadronic ratio < 1 at the worst case (kappa=1.5, E_had=0.5 m)
        mgs = np.geomspace(1, 300, 400); ok = [x for x in mgs
              if 0.5 * m * row["br_had"] * yield_stau(m, KAPPA[1]) / bound(UU_1TEV, lifetime_s(m, x)) < 1]
        row["mG_max_hadBBN_worst"] = float(max(ok)) if ok else None
        out.append(row)
        print("%-13s m_stau %5.0f (x%.3f phys, x%.4f tree-mix, theta=%+.3f) chi1/stau=%.2f BRhad=%.1e mGmax(had,worst)=%s" % (
            tag, m, f_phys, f_tree, mat["theta"], row["m_chi1_over_m_stau"], row["br_had"], row["mG_max_hadBBN_worst"]))
        for c in row["cases"]:
            print("    %-14s m_G=%6.1f tau=%8.3g s kappa=%.1f  had ratio %.2g-%.2g (%s)  tau-meson ratio %.2g (%s)" % (
                c["mG"], c["m_G"], c["tau_s"], c["kappa"], c["ratio_had"][0], c["ratio_had"][1], "/".join(c["verdict_had"]),
                c["ratio_taumeson"], c["verdict_taumeson"]))
    json.dump(out, open(os.path.join(HERE, "results_bbn77.json"), "w"), indent=1)
