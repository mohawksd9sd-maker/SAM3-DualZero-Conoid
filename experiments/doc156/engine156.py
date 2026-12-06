"""Doc 156 engine: a small exterior-calculus engine (4th-order finite differences, numeric Hodge star) plus the
Gibbons-Hawking / Taub-NUT forms used in doc 156.  Originator: Shawn Dykes.  Criteria: criteria156.json (+ amendment156.json)."""
import itertools, math
import numpy as np

Q = 0.5                    # q
ELL = 4 * math.pi * Q      # circle length (smooth at the centre)
H = 2e-3                   # finite-difference step

_comb_cache, _tab_cache = {}, {}


def combos(n, k):
    key = (n, k)
    if key not in _comb_cache:
        L = list(itertools.combinations(range(n), k))
        _comb_cache[key] = (L, {c: i for i, c in enumerate(L)}, np.array(L, dtype=int).reshape(len(L), k))
    return _comb_cache[key]


def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def d_table(n, k):
    key = ("d", n, k)
    if key not in _tab_cache:
        Jl, _, _ = combos(n, k + 1)
        _, Ik, _ = combos(n, k)
        rows = []
        for J in Jl:
            terms = []
            for j in range(k + 1):
                terms.append(((-1) ** j, J[j], Ik[J[:j] + J[j + 1:]]))
            rows.append(terms)
        _tab_cache[key] = rows
    return _tab_cache[key]


def star_table(n, k):
    key = ("s", n, k)
    if key not in _tab_cache:
        Jl, _, _ = combos(n, n - k)
        _, Ik, _ = combos(n, k)
        comp, sg = [], []
        for J in Jl:
            I = tuple(i for i in range(n) if i not in J)
            comp.append(Ik[I]); sg.append(perm_sign(I + J))
        _tab_cache[key] = (np.array(comp), np.array(sg, float))
    return _tab_cache[key]


def compound(ginv, k):
    n = ginv.shape[0]
    if k == 0:
        return np.ones((1, 1))
    _, _, arr = combos(n, k)
    sub = ginv[arr[:, None, :, None], arr[None, :, None, :]]
    return np.linalg.det(sub)


def fd_partials(fn, p):
    """partial derivatives of an array-valued fn at p: shape (n, len)"""
    n = len(p)
    out = []
    for i in range(n):
        e = np.zeros(n); e[i] = 1.0
        out.append((-fn(p + 2 * H * e) + 8 * fn(p + H * e) - 8 * fn(p - H * e) + fn(p - 2 * H * e)) / (12 * H))
    return np.array(out)


class Eng:
    def __init__(self, n, metric):
        self.n, self.metric = n, metric

    def d(self, fn, k):
        n = self.n
        tab = d_table(n, k)

        def out(p):
            P = fd_partials(fn, p)
            return np.array([sum(s * P[i, idx] for s, i, idx in terms) for terms in tab])
        return out

    def star(self, fn, k):
        n = self.n
        comp, sg = star_table(n, k)

        def out(p):
            g = self.metric(p)
            ginv = np.linalg.inv(g)
            sq = math.sqrt(abs(np.linalg.det(g)))
            a = fn(p)
            raised = compound(ginv, k) @ a
            return sq * sg * raised[comp]
        return out

    def delta(self, fn, k):
        n = self.n
        s = (-1) ** (n * (k + 1) + 1)
        D = self.d(self.star(fn, k), n - k)
        S = self.star(D, n - k + 1)
        return lambda p: s * S(p)

    def lap(self, fn, k):
        n = self.n
        parts = []
        if k > 0:
            parts.append(self.d(self.delta(fn, k), k - 1))
        if k < n:
            parts.append(self.delta(self.d(fn, k), k + 1))
        return lambda p: sum(f(p) for f in parts)

    def norm2(self, fn, k):
        n = self.n

        def out(p):
            ginv = np.linalg.inv(self.metric(p))
            a = fn(p)
            return float(a @ compound(ginv, k) @ a)
        return out


# ---------------- wedge ----------------
def wedge_table(n, k, l):
    key = ("w", n, k, l)
    if key not in _tab_cache:
        Kl, _, _ = combos(n, k); Ll, _, _ = combos(n, l)
        _, Midx, _ = combos(n, k + l)
        ent = []
        for a, I in enumerate(Kl):
            for b, J in enumerate(Ll):
                if set(I) & set(J):
                    continue
                M = tuple(sorted(I + J))
                ent.append((a, b, Midx[M], perm_sign(I + J)))
        _tab_cache[key] = np.array(ent, dtype=int)
    return _tab_cache[key]


def wedge(a, k, b, l, n):
    out = np.zeros(len(combos(n, k + l)[0]))
    if k + l > n:
        return out
    t = wedge_table(n, k, l)
    np.add.at(out, t[:, 2], t[:, 3] * a[t[:, 0]] * b[t[:, 1]])
    return out


def form_from_terms(n, k, terms):
    """terms: list of (coef_fn(p) or const, index tuple in any order)"""
    _, idx, _ = combos(n, k)
    prepared = []
    for c, ind in terms:
        if len(set(ind)) < k:
            continue
        s = perm_sign(ind)
        prepared.append((c, s, idx[tuple(sorted(ind))]))

    def out(p):
        arr = np.zeros(len(idx))
        for c, s, j in prepared:
            arr[j] += s * (c(p) if callable(c) else c)
        return arr
    return out


# ---------------- Gibbons-Hawking / Taub-NUT ----------------
def Vf(x):
    return 1.0 + Q / np.linalg.norm(x)


def Avec(x):
    r = np.linalg.norm(x)
    return np.array([Q * x[1] / (r * (r + x[2])), -Q * x[0] / (r * (r + x[2])), 0.0])


def g_tn(p4):
    x = p4[:3]; V = Vf(x); A = Avec(x)
    g = np.zeros((4, 4))
    g[:3, :3] = V * np.eye(3) + np.outer(A, A) / V
    g[:3, 3] = A / V; g[3, :3] = A / V; g[3, 3] = 1.0 / V
    return g


def g_7(p7):
    g = np.eye(7); g[3:, 3:] = g_tn(p7[3:]); return g


ENG4 = Eng(4, g_tn)
ENG7 = Eng(7, g_7)
EPS3 = np.zeros((3, 3, 3))
for (a, b, c), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS3[a, b, c] = s


def omega_terms(a, off):
    """omega_a = eta ^ dx_a - V sum_{b<c} eps_abc dx_b ^ dx_c ; TN coordinate indices off+(0,1,2) = x, off+3 = tau"""
    T = [(1.0, (off + 3, off + a))]
    for i in range(3):
        T.append(((lambda p, i=i: Avec(p[off:off + 3])[i]), (off + i, off + a)))
    for b in range(3):
        for c in range(b + 1, 3):
            if EPS3[a, b, c] != 0:
                T.append(((lambda p, s=EPS3[a, b, c]: -s * Vf(p[off:off + 3])), (off + b, off + c)))
    return T


def lam_terms(off, fac=None):
    """V^{-1} eta as a 1-form; fac(p) optional extra coefficient"""
    f = fac or (lambda p: 1.0)
    T = [((lambda p: f(p) / Vf(p[off:off + 3])), (off + 3,))]
    for i in range(3):
        T.append(((lambda p, i=i: f(p) * Avec(p[off:off + 3])[i] / Vf(p[off:off + 3])), (off + i,)))
    return T
