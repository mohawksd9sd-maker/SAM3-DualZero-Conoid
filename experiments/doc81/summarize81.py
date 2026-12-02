"""Collect micrOMEGAs relic outputs (out_*.txt) for the doc 80 window points into results_relic81.json.
Framework/questions: Shawn Dykes."""
import glob, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for fn in sorted(glob.glob(os.path.join(HERE, "out_[01]*.txt"))):
    o = open(fn).read()
    g = lambda k: float(re.search(k + r" Xf=\S+ Omega=(\S+)", o).group(1))
    mass = dict(re.findall(r"^MASS (\S+) (\S+)", o, re.M))
    lsp, ml = re.search(r"^LSP (\S+) mass (\S+)", o, re.M).groups()
    rows.append(dict(file=os.path.basename(fn), lsp=lsp, m_lsp=float(ml), m_stau1=float(mass["~l1"]), m_chi2=float(mass["~o2"]),
                     m_cha1=float(mass["~1+"]), bino_fraction_Zn11=float(re.search(r"Zn11..14 (\S+)", o).group(1)),
                     xf=float(re.search(r"OMEGA_FULL Xf=(\S+)", o).group(1)),
                     omega_no_coann=g("OMEGA_NOCOANN"), omega_fast=g("OMEGA_FAST"), omega_full=g("OMEGA_FULL"),
                     channels=[l.strip() for l in o.splitlines() if re.match(r"^\s+\d+% ", l)][:8]))
    r = rows[-1]
    print("%-22s LSP %s %.0f stau1 %.0f (ratio %.3f) Omega h2: no-coann %.3g, full %.3g (x%.0f over 0.12)" % (
        r["file"], r["lsp"], r["m_lsp"], r["m_stau1"], r["m_stau1"] / r["m_lsp"], r["omega_no_coann"], r["omega_full"], r["omega_full"] / 0.12))
json.dump(dict(tool="micrOMEGAs 6.2.4 (Zenodo 15676046, md5 348dd32d5dc328d038a700ede4bf2401), MSSM model, relic81.c",
               cosmology="standard radiation-dominated freeze-out, T_R >> T_f, no entropy injection", rows=rows),
          open(os.path.join(HERE, "results_relic81.json"), "w"), indent=1)
