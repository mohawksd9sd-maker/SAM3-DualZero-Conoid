"""Doc 86 (1): full sparticle spectra at the doc 83 baseline M_S.
Source: the doc 81 SOFTSUSY spectra (slha/stau_<tag>.slha, the doc 77 v4_ewsb2 points run through SOFTSUSY 4.1.13 [D]).
Doc 84 rescaled the stau mass linearly with M_S(doc 83)/M_S(doc 77 v4); here the SAME factor
r = m_stau(doc 84) / m_stau1(doc 81 SLHA) is applied to every sparticle and heavy-Higgs mass and to the soft
parameters (MSOFT, HMIX mu, A-terms are dimensionful).  SM masses (W, h) are left as they are.  Mixing matrices
are unchanged by a common rescale (they depend on mass ratios only).  This is the doc 84 linear-rescale
approximation [D, approximation], now applied to the whole spectrum.  Framework/questions: Shawn Dykes."""
import json, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]
SM_KEEP = {6, 24, 25, 5, 15, 23}
SCALE_BLOCKS = {"MASS", "MSOFT"}


def read_mass(path):
    out, blk = {}, None
    for ln in open(path):
        s = ln.split("#")[0].split()
        if ln[:5].upper() == "BLOCK":
            blk = ln.split()[1].upper(); continue
        if blk == "MASS" and len(s) >= 2:
            out[int(s[0])] = float(s[1])
    return out


def ratio(tag):
    d84 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))["points"]}
    m = read_mass(os.path.join(EXP, "doc81", "slha", "stau_%s.slha" % tag))
    return d84[tag]["m_stau"] / m[1000015]


def rescale(tag, out_path):
    r = ratio(tag)
    src = os.path.join(EXP, "doc81", "slha", "stau_%s.slha" % tag)
    blk, lines = None, []
    for ln in open(src):
        if ln[:5].upper() == "BLOCK":
            blk = ln.split()[1].upper(); lines.append(ln); continue
        s = ln.split("#")[0].split()
        if blk == "MASS" and len(s) == 2 and int(s[0]) not in SM_KEEP and int(s[0]) > 30:
            ln = ln.replace(s[1], "%.8e" % (float(s[1]) * r), 1)
        elif blk == "MSOFT" and len(s) == 2:
            k = int(s[0]); v = float(s[1])
            v = v * r * r if k in (21, 22) else v * r      # mH1^2, mH2^2 are squared
            ln = ln.replace(s[1], "%.8e" % v, 1)
        elif blk == "HMIX" and len(s) == 2 and int(s[0]) in (1, 4):
            v = float(s[1]) * (r if int(s[0]) == 1 else r * r)
            ln = ln.replace(s[1], "%.8e" % v, 1)
        elif blk in ("AU", "AD", "AE") and len(s) == 3:
            ln = ln.replace(s[2], "%.8e" % (float(s[2]) * r), 1)
        lines.append(ln)
    open(out_path, "w").writelines(lines)
    return r


def write_mg_card(tag):
    """MadGraph param card: the rescaled SLHA plus SM masses MG needs in MASS and DECAY lines for t, Z, W, h [I]."""
    import re
    s = open(os.path.join(HERE, "slha", "%s.slha" % tag)).read()
    s = re.sub(r"(Block MASS[^\n]*\n)", r"\1         5     4.18000000e+00   # b (MSbar, [I])\n         6     1.72500000e+02   # top [I]\n        15     1.77686000e+00   # tau [I]\n        23     9.11876000e+01   # MZ [I]\n", s, count=1)
    s += "\nDECAY 6 1.42\nDECAY 23 2.4952\nDECAY 24 2.085\nDECAY 25 4.1e-3\n"
    open(os.path.join(HERE, "slha", "%s_mg.slha" % tag), "w").write(s)


if __name__ == "__main__":
    info = {}
    for t in TAGS:
        r = rescale(t, os.path.join(HERE, "slha", "%s.slha" % t))
        m = read_mass(os.path.join(HERE, "slha", "%s.slha" % t))
        info[t] = dict(r=r, masses={k: v for k, v in m.items()})
        print(t, "r=%.4f stau1=%.1f eR=%.1f eL=%.1f chi1=%.1f chi2=%.1f cha1=%.1f stau2=%.1f gl=%.0f sqL=%.0f" % (
            r, m[1000015], m[2000011], m[1000011], m[1000022], abs(m[1000023]), m[1000024], m[2000015], m[1000021], m[1000002]))
        write_mg_card(t)
    json.dump(info, open(os.path.join(HERE, "spectra86.json"), "w"), indent=1)
