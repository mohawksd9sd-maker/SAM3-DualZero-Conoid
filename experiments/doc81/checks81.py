"""Doc 81 item 3: small checks of external inputs that can be checked with tools already in the repo.
(a) stau -> tau + gravitino width used in doc 76 vs the goldstino-equivalence limit (m_G << m_stau);
(b) R-parity bookkeeping: R = (-1)^(3(B-L)+2s) of the MSSM superpotential terms (the selection rule only; the
    BvdBvS statement that the spectral action respects the grading is NOT re-derived here);
(c) doc 79's reference spacing-ratio values <r> (Poisson / GOE / GUE) from our own random-matrix samples;
(d) a rough Coulomb-like Sommerfeld factor for stau pairs at freeze-out (an ESTIMATE, not part of micrOMEGAs' result).
Framework/questions: Shawn Dykes."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc76"))
from gravitino76 import width, MPBAR   # noqa: E402
out = {}

# (a) goldstino limit: Gamma = (m^2 - m_tau^2)^2 ... -> m^5/(16 pi F^2) with F = sqrt(3) m_G Mbar_P (m_tau -> 0)
rows = []
for m, mG in ((1345.0, 22.8), (4417.0, 25.0), (6101.0, 25.4)):
    F2 = 3 * mG ** 2 * MPBAR ** 2
    g_gold = m ** 5 / (16 * math.pi * F2)
    rows.append(dict(m=m, mG=mG, ratio_doc76_over_goldstino=width(m, mG) / g_gold))
out["a_width_goldstino_limit"] = rows

# (b) R-parity of superpotential monomials: fields (B, L) of the superfield's scalar; R of the F-term = product of
# fermion-number-even parts.  For a superpotential term W, the bosonic part is R-even iff prod (-1)^(3(B-L)) = +1.
f = dict(Q=(1/3, 0), U=(-1/3, 0), D=(-1/3, 0), L=(0, 1), E=(0, -1), Hu=(0, 0), Hd=(0, 0))
def P(*fs):
    s = sum(3 * (f[x][0] - f[x][1]) for x in fs)
    return int(round((-1) ** round(s)))
terms = {"Hu Q U": ("Hu", "Q", "U"), "Hd Q D": ("Hd", "Q", "D"), "Hd L E": ("Hd", "L", "E"), "mu Hu Hd": ("Hu", "Hd"),
         "L L E": ("L", "L", "E"), "L Q D": ("L", "Q", "D"), "U D D": ("U", "D", "D"), "kappa L Hu": ("L", "Hu")}
out["b_matter_parity"] = {k: P(*v) for k, v in terms.items()}

# (c) <r> for Poisson, GOE, GUE (bulk of N=400 matrices, 200 samples)
rng = np.random.default_rng(81)
def rmean(lev):
    s = np.diff(np.sort(lev)); r = np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1]); return r.mean()
N, S = 400, 200
goe, gue, poi = [], [], []
for _ in range(S):
    A = rng.normal(size=(N, N)); H = (A + A.T) / 2; e = np.linalg.eigvalsh(H); goe.append(rmean(e[N // 4:3 * N // 4]))
    B = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); H = (B + B.conj().T) / 2; e = np.linalg.eigvalsh(H); gue.append(rmean(e[N // 4:3 * N // 4]))
    poi.append(rmean(rng.uniform(size=N // 2)))
out["c_r_reference"] = dict(poisson=float(np.mean(poi)), goe=float(np.mean(goe)), gue=float(np.mean(gue)),
                            poisson_exact=2 * math.log(2) - 1, doc79_values=dict(poisson=0.386, goe=0.531, gue=0.600, gse=0.674, source="doc 79 table, Atas et al. 2013"))

# (d) Sommerfeld S = X/(1-exp(-X)), X = pi alpha / v, v = relative velocity / 2 ~ sqrt(3/x_f)/... at x_f ~ 23
xf = 23.4; v = math.sqrt(3.0 / xf)          # single-particle rms speed; relative/2 ~ v
out["d_sommerfeld_estimate"] = {}
for lab, a in (("photon alpha(m)=1/128", 1 / 128.), ("photon + Higgs-exchange alpha_eff=0.03", 0.03), ("generous alpha_eff=0.1", 0.1)):
    X = math.pi * a / v
    out["d_sommerfeld_estimate"][lab] = X / (1 - math.exp(-X))
json.dump(out, open(os.path.join(HERE, "results_checks81.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
