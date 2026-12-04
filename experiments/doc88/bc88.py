"""Doc 88: the spectral-action soft boundary of Beenakker-van den Broek-van Suijlekom taken literally at Lambda.
BvdBvS (arXiv:1409.5983 eqs. scalar-mass-term3, scalar-mass-gaugino, trilinear; NCMSSM 1409.5984 eq. ncmssm-rs) [R]:
   m^2(phi_ij) = 2 (r_i N_i + r_j N_j) M^2  -  4 (f2/f0) Lambda^2        (universal gaugino mass M, field-normalised)
   A_ijk / M   = r_i N_i + r_j N_j + r_k N_k   (assumed: A-term normalised like the Yukawa; sign s = +/-1 [C])
   NCMSSM, 3 generations: r_2 = r_3 = 3/18 = 1/6, r_1 = 9/33 = 3/11 (Higgs-doubling variant: r_2 = 3/20, r_1 = 1/4).
Block content (which N_i meet at each sfermion): Q:(2_L,3) U,D:(1_R,3) L,H_u,H_d:(1_R,2_L) E:(1_R,1)
   A_t = A_b: (1_R, 2_L, 3);  A_tau: (1_R, 1, 2_L).
The only remaining freedom is the universal offset delta = -4 (f2/f0) Lambda^2 (zero if the moment f2 vanishes) and the
sign s.  We scan delta/M^2 and run SOFTSUSY (EXTPAR non-universal input) + micrOMEGAs flav88 as in scan88.
Framework/questions: Shawn Dykes."""
import json, math, os, re, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import scan88 as S   # noqa: E402

VARIANTS = {"ncmssm": dict(r1=3 / 11, r2=1 / 6, r3=1 / 6), "higgs_doubled": dict(r1=1 / 4, r2=3 / 20, r3=1 / 6)}


def coeffs(r1, r2, r3):
    c = dict(Q=2 * (2 * r2 + 3 * r3), U=2 * (r1 + 3 * r3), D=2 * (r1 + 3 * r3), L=2 * (r1 + 2 * r2), E=2 * (2 * r1), H=2 * (r1 + 2 * r2))
    a = dict(t=r1 + 2 * r2 + 3 * r3, tau=2 * r1 + 2 * r2)
    return c, a


def run(var, delta, sgn):
    c, a = coeffs(**VARIANTS[var])
    M = S.M12
    m2 = {k: (v + delta) * M * M for k, v in c.items()}
    if min(m2.values()) <= 0:
        return dict(var=var, delta=delta, sgn=sgn, valid=False, flags=["negative m^2 at Lambda"])
    mm = {k: math.sqrt(v) for k, v in m2.items()}
    inp = S.TEMPLATE.format(alpha_s=S.AS, mt=S.MT, m0=mm["L"], m12=M, tanb=S.TANB, A0=sgn * a["t"] * M, Lam=S.LAM)
    ext = ["   11   %.6e" % (sgn * a["t"] * M), "   12   %.6e" % (sgn * a["t"] * M), "   13   %.6e" % (sgn * a["tau"] * M),
           "   21   %.6e" % m2["H"], "   22   %.6e" % m2["H"]]
    for i in (31, 32, 33): ext.append("   %d   %.6e" % (i, mm["L"]))
    for i in (34, 35, 36): ext.append("   %d   %.6e" % (i, mm["E"]))
    for i in (41, 42, 43): ext.append("   %d   %.6e" % (i, mm["Q"]))
    for i in (44, 45, 46): ext.append("   %d   %.6e" % (i, mm["U"]))
    for i in (47, 48, 49): ext.append("   %d   %.6e" % (i, mm["D"]))
    inp = inp.replace("Block EXTPAR\n", "Block EXTPAR\n" + "\n".join(ext) + "\n")
    env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
    p = subprocess.run([S.SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=600)
    spi = p.stdout.split("Block SPINFO")[1].split("Block")[0] if "Block SPINFO" in p.stdout else ""
    flags = [l.split("#")[0].strip()[1:].strip() for l in spi.splitlines() if re.match(r"^\s+[34]\s", l)]
    invalid = any(re.match(r"^\s+4\s", l) for l in spi.splitlines())
    b = S.parse_slha(p.stdout)
    row = dict(var=var, delta=delta, sgn=sgn, flags=flags, m2_over_M2={k: v + delta for k, v in c.items()}, A_over_M=dict(t=sgn * a["t"], tau=sgn * a["tau"]))
    if "MASS" not in b:
        row["valid"] = False
        return row
    fn = os.path.join(HERE, "slha", "bc_%s_%+.3f_%+d.slha" % (var, delta, sgn)); open(fn, "w").write(p.stdout)
    m = b["MASS"]
    row.update({v: abs(m.get((k,), float("nan"))) for k, v in S.NAMES.items()})
    odd = {k: row[k] for k in ("stau1", "snutau", "chi1", "cha1", "gluino", "stop1", "selR")}
    row["lsp"] = min(odd, key=odd.get)
    row["valid"] = bool(not invalid)
    if row["valid"]:
        row.update(S.flav(fn))
    return row


if __name__ == "__main__":
    out = []
    for var in VARIANTS:
        for sgn in (+1, -1):
            for delta in np.round(np.arange(-1.0, 1.01, 0.1), 3):
                r = run(var, float(delta), sgn)
                out.append(r)
                print(var, sgn, "%+.1f" % delta, r["valid"], r.get("lsp"), "stau1=%.0f chi1=%.0f A=%.0f h=%.1f" % (r.get("stau1", 0), r.get("chi1", 0), r.get("A", 0), r.get("h", 0)), r["flags"][:3], flush=True)
    c, a = coeffs(**VARIANTS["ncmssm"])
    json.dump(dict(coeffs_ncmssm=c, A_ncmssm=a, coeffs_hd=coeffs(**VARIANTS["higgs_doubled"]), rows=out),
              open(os.path.join(HERE, "results_bc88.json"), "w"), indent=1, default=float)
