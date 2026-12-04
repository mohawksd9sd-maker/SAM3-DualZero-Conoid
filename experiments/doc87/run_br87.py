"""Doc 87 driver (1): hadronic BR per point, both interference signs, at m_G = 1 GeV and at the doc 84 m_G ceiling,
plus the Q (m_qqbar) spectrum used to weight the PYTHIA hadron yields.  Framework/questions: Shawn Dykes."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import br87 as B   # noqa: E402
sp = json.load(open(os.path.join(EXP, "doc86", "spectra86.json")))
d84 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))["points"]}
out = dict(checks=dict(ward=[B.ward_check(eta=e) for e in (1.0, -1.0, 0.0)],
                       C_over_M1_2sqrt2_F=B.C_vertex(1000.0, 1e20) / (1000.0 / (2 * 2 ** 0.5 * 1e20)),
                       steffen_like_1TeV_M1_1p1=[B.br_had(1000.0, 10.0, 1100.0, e, n=40, nQ=30) for e in (1.0, -1.0)]),
           points=[])
for t, s in sp.items():
    m = s["masses"]["1000015"]; M1 = abs(s["masses"]["1000022"])
    row = dict(tag=t, m_stau=m, M1=M1, mG_max_doc84=d84[t]["mG_max_allowed"], br={})
    for mG in (1.0, d84[t]["mG_max_allowed"]):
        for e in (1.0, -1.0):
            if mG == 1.0:
                br, Qs, spec = B.br_had(m, mG, M1, e, n=40, nQ=30, return_spectrum=True)
                row["Q"] = Qs.tolist(); row["spec_eta%+d" % e] = spec.tolist()
                br1 = B.br_had(m, mG, M1, e, Qmin=1.0, n=40, nQ=30)
                row["br"]["mG1_Qmin1_eta%+d" % e] = br1
            else:
                br = B.br_had(m, mG, M1, e, n=40, nQ=30)
            row["br"]["mG%.3g_eta%+d" % (mG, e)] = br
    out["points"].append(row)
    print(t, "m=%.0f M1/m=%.2f" % (m, M1 / m), {k: "%.3e" % v for k, v in row["br"].items()}, flush=True)
print(out["checks"])
json.dump(out, open(os.path.join(HERE, "results_br87.json"), "w"), indent=1)
