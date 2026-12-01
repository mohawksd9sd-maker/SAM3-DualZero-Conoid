"""Doc 77 item 3 (Hamiltonian side).  Question: Shawn Dykes.
SU(2) Kogut-Susskind Hamiltonian on ONE gauge-invariant plaquette (4 links, Gauss law -> all links carry the same j).
Basis: characters chi_j(U_p), j = 0, 1/2, ..., jmax (orthonormal in Haar measure).  Lattice units (a = 1):
    H0 = (g^2/2) * 4 * C(j)  +  (4/g^2) * (1 - chi_{1/2}/2),       C(j) = j(j+1),  chi_{1/2} chi_j = chi_{j-1/2} + chi_{j+1/2}
Dual-Zero variants (no level is 'absolute zero'):
  DZ-ladder : C(j) -> C(j) + eps(2j+1),  eps(n) = w0 (-1)^n n^-n, w0 = 0.927   (DZ weights on the representation ladder)
  DZ-floor  : H -> H + (eps0/a)(1 - |0><0|)  (a hand-made spectral floor; shifts every excited level by eps0/a)
Outputs the gap E1-E0 for each, vs g^2.  The single plaquette has no continuum limit of its own; what is tracked is
whether the DZ change of the gap is a finite fraction of the gap as g -> 0 (asymptotic-freedom direction)."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "code"))
from dual_zero_constructive import epsilon  # locked generator


def gap(g2, jmax=60, variant="none", eps0=0.1):
    js = np.arange(0, jmax + 0.5, 0.5); n = len(js)
    C = js * (js + 1)
    if variant == "ladder":
        C = C + np.array([epsilon(int(round(2 * j + 1))) for j in js])
    H = np.diag(2.0 * g2 * C + 4.0 / g2)
    off = -(4.0 / g2) * 0.5 * np.ones(n - 1)
    H += np.diag(off, 1) + np.diag(off, -1)
    w, v = np.linalg.eigh(H)
    d = w[1] - w[0]
    if variant == "floor":
        d += eps0  # every excited state lifted by eps0 (vacuum is the reference)
    low = float(v[0, 0] ** 2 + v[1, 0] ** 2)  # vacuum weight on j=0 and j=1/2
    return float(d), low


if __name__ == "__main__":
    rows = []
    for g2 in [4.0, 2.0, 1.0, 0.5, 0.25, 0.1, 0.05, 0.02, 0.01]:
        jm = max(40, int(8 / np.sqrt(g2)) + 20)
        d0, low = gap(g2, jm)
        dl, _ = gap(g2, jm, "ladder")
        df, _ = gap(g2, jm, "floor")
        rows.append(dict(g2=g2, jmax=jm, gap0=d0, gap_ladder=dl, rel_ladder=(dl - d0) / d0, gap_floor=df,
                         vac_weight_j0_j12=low))
        print("g^2=%5.2f  gap0=%.5f  DZ-ladder=%.5f (rel %+.2e)  DZ-floor=%.5f  vac weight(j<=1/2)=%.3e" %
              (g2, d0, dl, (dl - d0) / d0, df, low))
    json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_hamiltonian.json"), "w"), indent=1)
