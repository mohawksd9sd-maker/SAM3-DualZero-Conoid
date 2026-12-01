"""Check the antiunitary symmetry T = K o (u -> -u) of the repo Hermitian conoid Dirac (K = complex conjugation)."""
import sys, json
import numpy as np
from scipy import sparse
from pathlib import Path
_c = Path(__file__).resolve().parents[2] / "code"
sys.path.insert(0, str(_c) if _c.exists() else "/workspace/sam3-work/code")
from aps_hermitian import Grid2D, build_hermitian_dirac, conoid_f
Nu, Nv = 32, 48
g = Grid2D(Nu=Nu, Nv=Nv, u_min=-6, u_max=6, periodic_u=False, periodic_v=True)
D, u, v = build_hermitian_dirac(g, lambda U, V: conoid_f(U, V), aps_strength=8.0)
I, J, S = [a.ravel() for a in np.meshgrid(np.arange(Nu), np.arange(Nv), np.arange(2), indexing="ij")]
n = D.shape[0]
Pu = sparse.csr_matrix((np.ones(n), (((Nu - 1 - I) * Nv + J) * 2 + S, (I * Nv + J) * 2 + S)), shape=(n, n))
res = {"||Pu conj(D) Pu - D|| / ||D||": float(sparse.linalg.norm(Pu @ D.conj() @ Pu - D) / sparse.linalg.norm(D))}
print(json.dumps(res)); json.dump(res, open("antiunitary_check.json", "w"))
