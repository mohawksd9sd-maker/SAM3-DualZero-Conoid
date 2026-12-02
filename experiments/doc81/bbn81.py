"""Doc 81 item 3: replace doc 76/77's assumed stau yield (Pradler-Steffen kappa = 0.4-1.5) by our own freeze-out yield.
micrOMEGAs 6.2.4 (MSSM model, tree-level, standard radiation era) on SOFTSUSY spectra of the five doc 76/77 points
(slha/stau_*.slha), Y = Omega h^2 * 3.644e-9 GeV / m_stau  [Y = n/s; rho_c/(s0 h^2) = 3.644e-9 GeV], counting
stau + anti-stau.  kappa_ours = Y / (1e-13 m/100 GeV).  The doc 77 BBN injection is then recomputed with kappa_ours
(applied at doc 77's rescaled m_stau; kappa varies slowly with m, an approximation).  The BBN *bounds* (KKMT, by eye)
and the hadronic BR (Steffen, by eye) are unchanged and still external.  Framework/questions: Shawn Dykes."""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc77")); sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
from gravitino76 import lifetime_s, KAPPA, OMEGA_DM   # noqa: E402
from bbn77 import br_had, bound, UU_1TEV, TT_1TEV, verdict   # noqa: E402
import numpy as np   # noqa: E402

C = 3.644e-9
b77 = {r["tag"]: r for r in json.load(open(os.path.join(HERE, "..", "doc77", "results_bbn77.json")))}
g76 = {r["tag"]: r for r in json.load(open(os.path.join(HERE, "..", "doc76", "results_gravitino76.json")))}
out = []
for tag in b77:
    o = open(os.path.join(HERE, "out_stau_%s.txt" % tag)).read()
    om = float(re.search(r"OMEGA_FULL Xf=\S+ Omega=(\S+)", o).group(1))
    lsp, mss = re.search(r"^LSP (\S+) mass (\S+)", o, re.M).groups(); mss = float(mss)
    Y = om * C / mss; kap = Y / (1e-13 * mss / 100.0)
    r = b77[tag]; m = r["m_stau"]; Yd = kap * 1e-13 * m / 100.0
    row = dict(tag=tag, lsp=lsp, m_stau_softsusy=mss, omega_stau_h2=om, Y_softsusy=Y, kappa_ours=kap, kappa_doc76=list(KAPPA),
               m_stau_doc77=m, cases=[])
    mG_smdr = [c for c in r["cases"] if c["mG"] == "SMDR benchmark"][0]["m_G"]
    for lab, mG, m in (("benchmark", g76[tag]["mG_analogy"], r["m_stau"]), ("mG=100", 100.0, r["m_stau"]),
                       ("SMDR benchmark", mG_smdr, r["m_stau_smdr"])):
        Yd = kap * 1e-13 * m / 100.0
        tau = lifetime_s(m, mG)
        rh = [x * m * br_had(m) * Yd / bound(UU_1TEV, tau) for x in (0.1, 0.5)]
        rt = 0.5 * m * Yd / bound(TT_1TEV, tau)
        old = [c for c in r["cases"] if c["mG"] == lab]
        row["cases"].append(dict(mG=lab, m_G=mG, tau_s=tau, ratio_had=rh, verdict_had=[verdict(x) for x in rh], ratio_taumeson=rt,
                                 omega_ntp=mG * Yd / C,
                                 doc77_ratio_had_range=[min(c["ratio_had"][0] for c in old), max(c["ratio_had"][1] for c in old)]))
    m = r["m_stau"]; Yd = kap * 1e-13 * m / 100.0
    mgs = np.geomspace(1, 300, 400)
    ok = [x for x in mgs if 0.5 * m * br_had(m) * Yd / bound(UU_1TEV, lifetime_s(m, x)) < 1]
    row["mG_max_hadBBN_worst"] = float(max(ok)) if ok else None
    row["mG_max_ntp"] = OMEGA_DM * C / Yd
    out.append(row)
    print("%-13s m(SS)=%5.0f Omega_stau h2=%.3g kappa_ours=%.3f (doc76: 0.4-1.5) m(doc77)=%5.0f mGmax(had,worst)=%s mGmax(NTP)=%.0f" % (
        tag, mss, om, kap, m, row["mG_max_hadBBN_worst"], row["mG_max_ntp"]))
    for c in row["cases"]:
        print("    %-10s m_G=%6.1f tau=%8.3g s had ratio %.2g-%.2g (%s) [doc77 %.2g-%.2g] tau-meson %.2g Omega_NTP h2=%.3g" % (
            c["mG"], c["m_G"], c["tau_s"], c["ratio_had"][0], c["ratio_had"][1], "/".join(c["verdict_had"]),
            c["doc77_ratio_had_range"][0], c["doc77_ratio_had_range"][1], c["ratio_taumeson"], c["omega_ntp"]))
json.dump(out, open(os.path.join(HERE, "results_bbn81.json"), "w"), indent=1)
