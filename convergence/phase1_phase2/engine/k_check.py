"""SAM-3 (originator: Shawn Dykes). [C] check of the K-reduction: dim W^K for W = (a,b,c), K = diag SU(2)_12 x SU(2)_3, all labels <= 6.
Prediction [P]: dim W^K = 1 if c = 0 and a = b, else 0."""
import json, itertools, numpy as np
import sys; sys.path.insert(0, "vendor/cp3_mode_scan"); sys.dont_write_bytecode = True
from nk_cp3 import fock
tau = [1j * np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
res = {}; ok = True
for a, b, c in itertools.product(range(7), repeat=3):
    fa, da = fock(2, a); fb, db = fock(2, b); fc, dc = fock(2, c)
    Ia, Ib, Ic = np.eye(da), np.eye(db), np.eye(dc)
    gens = [np.kron(np.kron(fa(t), Ib), Ic) + np.kron(np.kron(Ia, fb(t)), Ic) for t in tau] + [np.kron(np.kron(Ia, Ib), fc(t)) for t in tau]
    Cs = sum(g.conj().T @ g for g in gens)
    dimK = int((np.linalg.eigvalsh((Cs + Cs.conj().T) / 2) < 1e-9).sum())
    pred = 1 if (c == 0 and a == b) else 0
    ok &= dimK == pred; res[f"{a},{b},{c}"] = dimK
json.dump(dict(originator="Shawn Dykes", dims=res, all_match_prediction=bool(ok)), open("../numerics/k_check.json", "w"), indent=1)
print("all match", ok, "nonzero:", [k for k, v in res.items() if v])
