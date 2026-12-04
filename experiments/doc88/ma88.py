"""Doc 88: sensitivity of the SOFTSUSY pseudoscalar mass (and hence Bs->mumu) to tan beta and M12 at the benchmarks.
Resolves whether the doc 77 (m_A/M_S ~ 0.45-0.50) vs doc 88 scan (~0.24) difference is a tan-beta effect."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import scan88 as S
out = []
M12_83 = S.M12
for (m0, A0) in [(0.5, 0.0), (0.0, 0.0), (0.8, -0.6)]:
    for tb in (57.0, 58.8, 59.7, 60.49, 61.2, 61.9):
        for m12 in (M12_83, 15422.9):
            S.TANB = tb; S.M12 = m12
            S.HERE = "/tmp/ma88"; r = S.point((m0, A0))
            o = dict(m0=m0, A0=A0, tanb=tb, M12=m12, valid=r["valid"], A=r.get("A"), MS=r.get("MS"), bsmumu=r.get("bsmumu"))
            out.append(o); print(o, flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_ma88.json"), "w"), indent=1, default=float)
