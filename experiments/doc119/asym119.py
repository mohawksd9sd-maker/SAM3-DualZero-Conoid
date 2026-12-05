"""Doc 119, part E (informational I1): how can a brane displacement appear at infinity on C(SU(3)/T^2)?
A circle-invariant displacement of one brane by a vector v of the residual SO(3) lies in the sector (U(1)_beta charge 0,
spin 1 of the residual SU(2)).  Using the doc 118 spectrum (coclosed 2-form eigenvalues mu, rates (lam+3)(lam+4) = mu), we list
the indicial rates of gamma-type (non-gauge) modes whose G-irrep contains that sector, and check that no mode at all has
rate -1 (the linear-in-displacement rate of the weak-coupling IIA picture, mu = 6)."""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "doc118"))
from links118 import build, reps, spectrum
def sector_count(act, dim):
    X = 1j * np.diag([1, 1, -2]) / 3; A = act(X); w, v = np.linalg.eig(A)
    Z = v[:, np.abs(w) < 1e-8]
    if Z.shape[1] == 0: return 0, 0
    Z = np.linalg.qr(Z)[0]
    T = [1j * np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / 2, np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], complex) / 2, 1j * np.diag([1, -1, 0]) / 2]
    C = -sum(Z.conj().T @ act(t) @ act(t) @ Z for t in T); ev = np.linalg.eigvalsh((C + C.conj().T) / 2)
    return int(Z.shape[1]), int(np.sum(np.isclose(ev, 2.0, atol=1e-6)))        # j(j+1) = 2 <-> spin 1
def run():
    S = build()["F3"]; rows = []; any_rate_minus1 = False
    for lab, act, dim, cas in reps("F3", S):
        n0, n1 = sector_count(act, dim)
        for m in spectrum(S, act, dim, mu_max=40.0):
            disc = math.sqrt(1 + 4 * max(m["mu"], 0)); lp, lm = (-7 + disc) / 2, (-7 - disc) / 2
            if abs(lp + 1) < 1e-6 or abs(lm + 1) < 1e-6: any_rate_minus1 = True
            rows.append(dict(rep=lab, casimir=round(cas, 4), mu=round(m["mu"], 4), gamma_mult=m["gamma_mult"], charge0_states=n0,
                             spin1_charge0=n1, lam_plus=round(lp, 4), lam_minus=round(lm, 4)))
    disp = [r for r in rows if r["gamma_mult"] > 0 and r["spin1_charge0"] > 0]
    decaying = sorted([(r["lam_plus"], r["rep"]) for r in disp if r["lam_plus"] < -1e-9] + [(r["lam_minus"], r["rep"]) for r in disp], reverse=True)
    return dict(rows=rows, displacement_sector_rows=disp, slowest_decaying_displacement_rate=decaying[0] if decaying else None,
                any_mode_at_rate_minus1=any_rate_minus1)
if __name__ == "__main__":
    import json; print(json.dumps(run(), indent=1))
