"""Doc 77 items (2)-(3): SOFTSUSY 4.1.13 at the doc-76 points with
  - EWSB / Higgs-mass loop order (Block SOFTSUSY 7) = 1 and 2, both with two-loop soft running;
    the 2-minus-1 difference of mu^2 and m_A^2 is the two-loop tadpole correction;
  - the physical stau_1 / neutralino_1 masses (Block MASS), i.e. stau L-R mixing included.
Note (correction to doc 76): doc 76 ran SOFTSUSY with Block SOFTSUSY 7 = 2, so its 'one-loop EWSB'
shift was in fact SOFTSUSY's tree -> (1+2)-loop tadpole shift."""
import json, math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
D76 = os.path.join(HERE, "..", "doc76")
sys.path.insert(0, D76)
from softsusy_2loop import TEMPLATE, parse_slha, SOFTPOINT, POINTS, load_point  # noqa: E402


def run(m0, A0, M12, tanb, Lam, ewsb_loops, alpha_s=0.1180, mt=172.57):
    inp = TEMPLATE.format(alpha_s=alpha_s, mt=mt, m0=m0 * M12, m12=M12, tanb=tanb, A0=A0 * M12, Lam=Lam)
    inp = inp.replace("    7   2\n", "    7   %d\n" % ewsb_loops)
    env = dict(os.environ)
    env.pop("SS_SOFT_1LOOP", None)
    p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=600)
    b = parse_slha(p.stdout)
    ms, hm, au, ae, mass = b["MSOFT"], b["HMIX"], b["AU"], b["AE"], b["MASS"]
    MS = math.sqrt(ms[(43,)] * ms[(46,)])
    t = hm[(2,)]
    mu2t = (ms[(21,)] - ms[(22,)] * t * t) / (t * t - 1)
    mA2t = ms[(21,)] + ms[(22,)] + 2 * mu2t
    stau_mix = b.get("STAUMIX", {})
    return dict(MS=MS, mu=hm[(1,)] / MS, mA2=hm[(4,)] / MS ** 2, mu2_tree=mu2t / MS ** 2, mA2_tree=mA2t / MS ** 2,
                tanb_run=t, At=au[(3, 3)] / MS, Atau=ae[(3, 3)] / MS,
                mL3=ms[(33,)] / MS, mE3=ms[(36,)] / MS, M1=ms[(1,)] / MS,
                stau1=abs(mass[(1000015,)]) / MS, stau2=abs(mass[(2000015,)]) / MS, chi1=abs(mass[(1000022,)]) / MS,
                snu_tau=abs(mass[(1000016,)]) / MS, gravitino=None,
                stau_mix=[stau_mix.get((1, 1)), stau_mix.get((1, 2))], ytau=b["YE"][(3, 3)])


def stau_matrix(mL, mE, Atau, mu, tanb, ytau, v=246.22, sw2=0.2312, MZ=91.1876, MS=1.0):
    """Tree-level stau mass^2 matrix (SLHA convention), masses in units of MS; returns (m1, m2, theta)."""
    cb2 = 1 / (1 + tanb * tanb)
    c2b = (1 - tanb * tanb) / (1 + tanb * tanb)
    mtau = ytau * v / math.sqrt(2) * math.sqrt(cb2) / MS
    mz2 = (MZ / MS) ** 2
    LL = mL ** 2 + mtau ** 2 + mz2 * c2b * (-0.5 + sw2)
    RR = mE ** 2 + mtau ** 2 - mz2 * c2b * sw2
    LR = mtau * (Atau - mu * tanb)
    tr, det = LL + RR, LL * RR - LR * LR
    disc = math.sqrt(max(tr * tr / 4 - det, 0.0))
    l1, l2 = tr / 2 - disc, tr / 2 + disc
    return math.sqrt(max(l1, 0.0)), math.sqrt(l2), 0.5 * math.atan2(2 * LR, LL - RR)


if __name__ == "__main__":
    out = []
    for tag, f, idx in POINTS:
        b, R, i = load_point(f, idx)
        M12 = R["M_S"] / i["MS_over_M12"]
        row = dict(tag=tag, b=b, M12=M12, tanb=R["tanb"], Lambda=R["Lambda"])
        for L in (1, 2):
            row["ewsb%d" % L] = run(b["m0"], b["A0"], M12, R["tanb"], R["Lambda"], L)
        s1, s2 = row["ewsb1"], row["ewsb2"]
        m1, m2, th = stau_matrix(s2["mL3"], s2["mE3"], s2["Atau"], s2["mu"], s2["tanb_run"], s2["ytau"], MS=s2["MS"])
        row["stau_tree_matrix"] = dict(m1=m1, m2=m2, theta=th, m_noMix=min(s2["mL3"], s2["mE3"]))
        out.append(row)
        print(tag, "mA2/MS2 tree %.4f 1L %.4f 2L %.4f | mu 1L %.3f 2L %.3f | stau1 %.4f (matrix %.4f, no-mix %.4f) chi1 %.4f" % (
            s2["mA2_tree"], s1["mA2"], s2["mA2"], s1["mu"], s2["mu"], s2["stau1"], m1, min(s2["mL3"], s2["mE3"]), s2["chi1"]), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_ss77.json"), "w"), indent=1)
