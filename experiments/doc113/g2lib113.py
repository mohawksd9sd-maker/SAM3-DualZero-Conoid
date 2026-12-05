"""Doc 113 helper: exterior algebra on su(3)/t and SU(3)-invariant G2 structures on (t) x SU(3)/T^2, built from the
Lie bracket (no formulas imported). Coframe e^1..e^6 dual to X12,Y12,X23,Y23,X31,Y31 (orthonormal for -1/2 tr); index 0 = dt."""
import itertools, numpy as np
def perm_sign(seq):
    s, a = 1, list(seq)
    for i in range(len(a)):
        for j in range(i+1, len(a)):
            if a[i] > a[j]: s = -s
            elif a[i] == a[j]: return 0
    return s
def norm_form(d):
    out = {}
    for k, v in d.items():
        s = perm_sign(k)
        if s == 0 or v == 0: continue
        kk = tuple(sorted(k)); out[kk] = out.get(kk, 0) + s * v
    return {k: v for k, v in out.items() if abs(v) > 1e-15}
def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb): continue
            k = ka + kb; s = perm_sign(k); kk = tuple(sorted(k))
            out[kk] = out.get(kk, 0) + s * va * vb
    return {k: v for k, v in out.items() if abs(v) > 1e-15}
def add(*fs, c=None):
    c = c or [1] * len(fs); out = {}
    for f, ci in zip(fs, c):
        for k, v in f.items(): out[k] = out.get(k, 0) + ci * v
    return {k: v for k, v in out.items() if abs(v) > 1e-14}
def scale(f, c): return {k: c * v for k, v in f.items()}
def evalf(f, idx):
    s = perm_sign(idx)
    return 0 if s == 0 else s * f.get(tuple(sorted(idx)), 0)
# su(3) and m
def E(i, j): M = np.zeros((3, 3), complex); M[i, j] = 1; return M
pairs = [(0, 1), (1, 2), (2, 0)]
basis = []
for (i, j) in pairs: basis += [E(i, j) - E(j, i), 1j * (E(i, j) + E(j, i))]
tb = [1j * np.diag([1, -1, 0]), 1j * np.diag([0, 1, -1])]
ip = lambda A, B: float(np.real(-0.5 * np.trace(A @ B)))
G = np.array([[ip(a, b) for b in basis] for a in basis]); assert np.allclose(G, np.eye(6))
# m-bracket structure constants C[a,b,c] : [e_a,e_b]_m = sum_c C[a,b,c] e_c ; indices 1..6 in 7D labelling
C = np.zeros((6, 6, 6)); Ct = np.zeros((2, 6, 6))
for a in range(6):
    for b in range(6):
        Br = basis[a] @ basis[b] - basis[b] @ basis[a]
        for c in range(6): C[a, b, c] = ip(Br, basis[c])
for h in range(2):
    for a in range(6):
        Br = tb[h] @ basis[a] - basis[a] @ tb[h]
        for c in range(6): Ct[h, a, c] = ip(Br, basis[c])
def d_m(f):
    """exterior derivative of an invariant form on m (indices 1..6)."""
    if not f: return {}
    p = len(next(iter(f)))
    out = {}
    for I in itertools.combinations(range(1, 7), p + 1):
        val = 0.0
        for j in range(p + 1):
            for k in range(j + 1, p + 1):
                rest = [I[l] for l in range(p + 1) if l not in (j, k)]
                for c in range(6):
                    cc = C[I[j] - 1, I[k] - 1, c]
                    if cc: val += (-1) ** (j + k) * cc * evalf(f, [c + 1] + rest)
        if abs(val) > 1e-13: out[I] = val
    return out
def t_action(f, h):
    """infinitesimal action of t-generator h on invariant form; zero iff T-invariant."""
    if not f: return {}
    p = len(next(iter(f))); out = {}
    for I in itertools.combinations(range(1, 7), p):
        val = 0.0
        for j in range(p):
            for c in range(6):
                cc = Ct[h, I[j] - 1, c]
                if cc:
                    J = list(I); J[j] = c + 1; val -= cc * evalf(f, J)
        if abs(val) > 1e-13: out[I] = val
    return out
def hodge7(f, scales):
    """Hodge star for metric dt^2 + sum scales[a]^2 (e^a)^2 (scales index 0..6, scales[0]=1); orientation 0123456."""
    out = {}
    full = tuple(range(7))
    for k, v in f.items():
        sk = np.prod([scales[i] for i in k]); comp = tuple(i for i in full if i not in k)
        sc = np.prod([scales[i] for i in comp])
        s = perm_sign(k + comp)
        out[comp] = out.get(comp, 0) + s * v / sk * sc   # orthonormal: *E^k = s E^comp
    return out
def norm2(f, scales):
    return sum((v / np.prod([scales[i] for i in k])) ** 2 for k, v in f.items())

# ---- SU(3)-invariant G2 structures on (t) x SU(3)/T^2 ----
OM = [{(1, 2): 1.0}, {(3, 4): 1.0}, {(5, 6): 1.0}]
RE = {(1, 3, 5): 1.0, (2, 4, 5): -1.0, (1, 4, 6): -1.0, (2, 3, 6): -1.0}
IM = {(1, 3, 6): 1.0, (2, 4, 6): -1.0, (1, 4, 5): 1.0, (2, 3, 5): 1.0}
def parts(a, th):
    """phi = dt^A + B, psi = dt^Cc + D in e-basis (index 0 = dt)."""
    A = add(*[scale(OM[i], a[i] ** 2) for i in range(3)])
    rho = add(RE, IM, c=[np.cos(th), np.sin(th)])
    B = scale(rho, a[0] * a[1] * a[2])
    phi = add(wedge({(0,): 1.0}, A), B)
    sc = [1.0, a[0], a[0], a[1], a[1], a[2], a[2]]
    psi = hodge7(phi, sc)
    Cc = {k[1:]: v for k, v in psi.items() if k[0] == 0}
    D = {k: v for k, v in psi.items() if k[0] != 0}
    return A, B, Cc, D, sc
def torsion(a, ap, th, h=1e-6):
    A, B, Cc, D, sc = parts(a, th)
    # t-derivatives via directional finite differences in a
    ap = np.asarray(ap, float); a = np.asarray(a, float)
    _, Bp_, _, Dp_, _ = parts(a + h * ap, th); _, Bm_, _, Dm_, _ = parts(a - h * ap, th)
    Bdot = add(Bp_, Bm_, c=[1 / (2 * h), -1 / (2 * h)]); Ddot = add(Dp_, Dm_, c=[1 / (2 * h), -1 / (2 * h)])
    dphi = add(wedge({(0,): 1.0}, add(Bdot, d_m(A), c=[1, -1])), d_m(B))
    dpsi = add(wedge({(0,): 1.0}, add(Ddot, d_m(Cc), c=[1, -1])), d_m(D))
    return dphi, dpsi, sc
def tnorm(a, ap, th):
    dphi, dpsi, sc = torsion(a, ap, th)
    return norm2(dphi, sc), norm2(dpsi, sc)
TH = np.pi / 2
def vec(f, keys): return np.array([f.get(k, 0.0) for k in keys])
K3 = [tuple(c) for c in itertools.combinations(range(7), 4)]
K5 = [tuple(c) for c in itertools.combinations(range(7), 5)]
def linsys(a):
    """torsion components = M ap + b (in orthonormal frame)."""
    def comp(ap):
        dphi, dpsi, sc = torsion(a, ap, TH)
        on = lambda f, K: np.array([f.get(k, 0.0) / np.prod([sc[i] for i in k]) for k in K])
        return np.concatenate([on(dphi, K3), on(dpsi, K5)])
    b = comp([0, 0, 0]); M = np.stack([comp(np.eye(3)[i]) - b for i in range(3)], 1)
    return M, b
def rhs(a):
    M, b = linsys(a); x, res, *_ = np.linalg.lstsq(M, -b, rcond=None)
    return x, float(np.linalg.norm(M @ x + b))

def torsion4(q, qp, h=1e-6):
    """q = (a1,a2,a3,theta); returns orthonormal-frame component vectors of dphi, dpsi."""
    q = np.asarray(q, float); qp = np.asarray(qp, float)
    A, B, Cc, D, sc = parts(q[:3], q[3])
    P = parts(q[:3] + h * qp[:3], q[3] + h * qp[3]); Mm = parts(q[:3] - h * qp[:3], q[3] - h * qp[3])
    Bdot = add(P[1], Mm[1], c=[1 / (2 * h), -1 / (2 * h)]); Ddot = add(P[3], Mm[3], c=[1 / (2 * h), -1 / (2 * h)])
    dphi = add(wedge({(0,): 1.0}, add(Bdot, d_m(A), c=[1, -1])), d_m(B))
    dpsi = add(wedge({(0,): 1.0}, add(Ddot, d_m(Cc), c=[1, -1])), d_m(D))
    on = lambda f, K: np.array([f.get(k, 0.0) / np.prod([sc[i] for i in k]) for k in K])
    return on(dphi, K3), on(dpsi, K5)
