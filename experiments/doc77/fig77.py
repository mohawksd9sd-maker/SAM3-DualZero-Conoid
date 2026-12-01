"""Doc 77 figure (PNG for local use, SVG for the text-only GitHub mirror).  Framework: Shawn Dykes."""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
FIGD = os.path.join(HERE, "..", "..", "docs", "hardening", "figures")
plt.rcParams["svg.fonttype"] = "none"
r77 = json.load(open(os.path.join(HERE, "results_rerun77.json")))
bbn = json.load(open(os.path.join(HERE, "results_bbn77.json")))
lab = {"r2_0.5_0": "(0.5, 0)", "r2_0.75_-0.2": "(0.75, -0.2)", "b2_0.3_-0.6": "(0.3, -0.6)", "b2_0.8_-0.6": "(0.8, -0.6)", "b2_0_0": "(0, 0)"}
fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
a = ax[0]
for i, (t, d) in enumerate(r77.items()):
    c = "C%d" % i
    v, s = d["v4_ewsb2"]["res"], d["smdr_ewsb2"]["res"]
    lo, hi = d["smdr_Qhalf"]["res"], d["smdr_Qtwo"]["res"]
    a.plot(v["Mt"], v["Mh"], "o", color=c, mfc="none", ms=8)
    a.plot(s["Mt"], s["Mh"], "s", color=c, ms=7, label=lab[t])
    a.plot([lo["Mt"], hi["Mt"]], [lo["Mh"], hi["Mh"]], "-", color=c, lw=1)
    a.annotate("", xy=(s["Mt"], s["Mh"]), xytext=(v["Mt"], v["Mh"]), arrowprops=dict(arrowstyle="->", color=c, lw=0.8))
a.add_patch(matplotlib.patches.Ellipse((172.5, 125.1), 2 * 1.218, 2 * 1.763, color="gold", alpha=0.35))
a.set_xlabel("$M_t$ (GeV)"); a.set_ylabel("$M_h$ (GeV)")
a.set_title("(a) exact unification: Buttazzo-v4 (open) vs SMDR (filled)\nline: SMDR matching scale $M_S/2$ to $2M_S$; gold: 1$\\sigma$")
a.legend(title="($m_0/M_{1/2}$, $A_0/M_{1/2}$)", fontsize=8)
b = ax[1]
x = range(len(bbn))
b.bar([i - 0.2 for i in x], [r["m_stau"] / 1e3 for r in bbn], 0.4, label="$\\tilde\\tau_1$ (SOFTSUSY pole, L-R mixed)")
b.bar([i + 0.2 for i in x], [r["m_stau"] * r["m_chi1_over_m_stau"] / 1e3 for r in bbn], 0.4, label="$\\tilde\\chi^0_1$ (bino)")
b.set_xticks(list(x)); b.set_xticklabels([lab[r["tag"]] for r in bbn], fontsize=8)
b.set_ylabel("mass (TeV), Buttazzo-v4 $M_S$"); b.set_title("(b) stau stays the lightest MSSM sparticle at all 5 points"); b.legend(fontsize=8)
c = ax[2]
mk = {"benchmark": "o", "mG=100": "^", "SMDR benchmark": "s"}
for i, r in enumerate(bbn):
    for cs in r["cases"]:
        if cs["kappa"] != 1.5: continue
        c.loglog(cs["tau_s"], cs["ratio_had"][1], mk[cs["mG"]], color="C%d" % i, ms=7)
        c.plot([cs["tau_s"]] * 2, [cs["ratio_had"][0] * 0.4 / 1.5, cs["ratio_had"][1]], "-", color="C%d" % i, lw=0.8)
c.axhline(1, color="r"); c.axhspan(0.1, 1, color="orange", alpha=0.2)
c.set_xlabel("stau lifetime (s)"); c.set_ylabel("hadronic injection / KKMT bound")
c.set_title("(c) hadronic BBN (by-eye bounds, order of magnitude)\no: $m_{3/2}$ benchmark, ^: 100 GeV, s: SMDR $M_S$; bar: $\\kappa$, $E_{had}$ range")
fig.tight_layout()
fig.savefig(os.path.join(FIGD, "77_smdr_stau_bbn.png"), dpi=110)
fig.savefig(os.path.join(FIGD, "77_smdr_stau_bbn.svg"))
print("ok")
