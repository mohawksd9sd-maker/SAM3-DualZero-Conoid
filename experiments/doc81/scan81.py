"""Fine m0 scan across the stau->bino LSP crossover (same setup as make_slha81.py), then micrOMEGAs 6.2.4 relic81 on
each valid SOFTSUSY spectrum.  Standard radiation-era freeze-out.  Framework/questions: Shawn Dykes."""
import os, sys, subprocess, json, re
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc77"))
from ss77 import TEMPLATE, SOFTPOINT, load_point, parse_slha   # noqa: E402
MO = "/workspace/tools/micromegas/micromegas_6.2.4/MSSM"


def relic(fn):
    p = subprocess.run(["./relic81", fn], cwd=MO, capture_output=True, text=True, timeout=3000)
    o = p.stdout
    g = lambda k: (lambda m: float(m.group(1)) if m else None)(re.search(k + r" Xf=\S+ Omega=(\S+)", o))
    lsp = re.search(r"^LSP (\S+) mass (\S+)", o, re.M)
    return dict(omega_nocoann=g("OMEGA_NOCOANN"), omega_full=g("OMEGA_FULL"),
                xf=float(re.search(r"OMEGA_FULL Xf=(\S+)", o).group(1)) if "OMEGA_FULL" in o else None,
                lsp=lsp.group(1) if lsp else None, mlsp=float(lsp.group(2)) if lsp else None,
                channels=[l.strip() for l in o.splitlines() if re.match(r"^\s+\d+% ", l)][:6])


if __name__ == "__main__":
    b, R, i = load_point("results_route2.json", 1)
    M12 = R["M_S"] / i["MS_over_M12"]
    fine = len(sys.argv) > 1 and sys.argv[1] == "fine"
    grid = [(m0, -0.6) for m0 in (0.884, 0.887, 0.890, 0.893)] + [(m0, 0.0) for m0 in (0.790, 0.795, 0.798)] if fine else \
           [(m0, -0.6) for m0 in (0.80, 0.82, 0.84, 0.85, 0.86, 0.87, 0.88, 0.95)] + [(m0, 0.0) for m0 in (0.80, 0.82, 0.84, 0.86, 0.88, 0.95)]
    rows = []
    for m0, A0 in grid:
        inp = TEMPLATE.format(alpha_s=0.1180, mt=172.57, m0=m0 * M12, m12=M12, tanb=R["tanb"], A0=A0 * M12, Lam=R["Lambda"])
        env = dict(os.environ); env.pop("SS_SOFT_1LOOP", None)
        p = subprocess.run([SOFTPOINT, "leshouches"], input=inp, capture_output=True, text=True, env=env, timeout=900)
        fn = os.path.join(HERE, "slha/scan_m0_%.3f_A0_%+.1f.slha" % (m0, A0))
        open(fn, "w").write(p.stdout)
        bl = parse_slha(p.stdout)
        flags = [l.strip() for l in p.stdout.splitlines() if re.match(r"^\s+[34]\s", l) and "#" in l and "SPINFO" not in l]
        row = dict(m0=m0, A0=A0, softsusy_flags=flags)
        if "MASS" in bl:
            m = bl["MASS"]
            row.update(stau1=abs(m[(1000015,)]), chi1=abs(m[(1000022,)]), mA=abs(m[(36,)]))
            row.update(relic(fn))
        rows.append(row)
        print(json.dumps({k: row.get(k) for k in ("m0", "A0", "stau1", "chi1", "mA", "lsp", "omega_full", "omega_nocoann", "softsusy_flags")}), flush=True)
    json.dump(dict(M12=M12, tanb=R["tanb"], Lambda=R["Lambda"], rows=rows), open(os.path.join(HERE, "results_scan81_fine.json" if fine else "results_scan81.json"), "w"), indent=1)
