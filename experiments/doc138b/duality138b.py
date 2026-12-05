"""Doc 138b part U - duality search on the untwisted period space of T7/S3 (doc 131).
Which linear maps of the 7 periods preserve the exact Hitchin volume Vol7 up to a constant, and does any of them
exchange the T0 (Re Omega) and T1 (J1 ^ dx7) directions?
Originator: Shawn Dykes. Criteria: experiments/doc138b/criteria138b.json (commit 7f6b710, pushed before any code). Free, local.
Every check is done two ways (see criteria U1_continuous, U1_discrete, U2)."""
import json, os, sys, math, itertools, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("doc131", "doc133", "doc134", "doc135"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
import joyce131 as j

rng = np.random.default_rng(13802)
TR = j.TRIPLES
NAMES = ["ReOmega(T0)", "J1dx7(T1)", "J2dx7", "J3dx7", "K12", "K23", "K13"]


# ---------------- exact arithmetic in Q(sqrt 3) ----------------
class Q3:
    """a + b sqrt(3) with a, b rational."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0): self.a, self.b = Fr(a), Fr(b)
    def __add__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q3(-s.a, -s.b)
    def __sub__(s, o): return s + (-(o if isinstance(o, Q3) else Q3(o)))
    def __rsub__(s, o): return Q3(o) - s
    def __mul__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - 3 * s.b * s.b; return Q3(s.a / n, -s.b / n)
    def __truediv__(s, o): o = o if isinstance(o, Q3) else Q3(o); return s * o.inv()
    def iszero(s): return s.a == 0 and s.b == 0
    def __eq__(s, o): o = o if isinstance(o, Q3) else Q3(o); return s.a == o.a and s.b == o.b
    def __float__(s): return float(s.a) + float(s.b) * math.sqrt(3)
    def __repr__(s): return f"({s.a}+{s.b}r3)"


H, R3H = Q3(Fr(1, 2)), Q3(0, Fr(1, 2))        # 1/2 and sqrt(3)/2


def exact_basis():
    """The 7 invariant 3-forms as {sorted triple: Q3}. Re Omega = Re(e^{-i pi/6} dz1 dz2 dz3) (doc 131); J_i dx7; and the
    three mixed forms K_kl, normalised to unit-modulus coefficients (|K_kl|^2 = 2), i.e. the S3-projection of dx dx dx7 legs."""
    B = []
    B.append({(0, 2, 4): R3H, (0, 2, 5): H, (0, 3, 4): H, (0, 3, 5): -R3H, (1, 2, 4): H, (1, 2, 5): -R3H, (1, 3, 4): -R3H, (1, 3, 5): -H})
    B += [{(0, 1, 6): Q3(1)}, {(2, 3, 6): Q3(1)}, {(4, 5, 6): Q3(1)}]
    B.append({(0, 2, 6): H, (0, 3, 6): R3H, (1, 2, 6): -R3H, (1, 3, 6): H})        # K12
    B.append({(2, 5, 6): Q3(1), (3, 4, 6): Q3(-1)})                                 # K23
    B.append({(0, 4, 6): H, (0, 5, 6): R3H, (1, 4, 6): -R3H, (1, 5, 6): H})        # K13
    return B


EXB = exact_basis()
BAS = np.zeros((35, 7))
for a, f in enumerate(EXB):
    for t, v in f.items(): BAS[TR.index(t), a] = float(v)


def tens_from_vec(v):
    T = np.zeros((7, 7, 7))
    for c, (a, b, d) in enumerate(TR):
        for p in itertools.permutations(range(3)):
            s = np.linalg.det(np.eye(3)[list(p)]); idx = [(a, b, d)[q] for q in p]
            T[idx[0], idx[1], idx[2]] += s * v[c]
    return T


FORMS = np.array([tens_from_vec(BAS[:, a]) for a in range(7)])
G = j.group()
P = sum(j.action3(g) for g in G) / len(G)


def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for k in range(i + 1, len(seq)):
            if seq[i] > seq[k]: s = -s
    return s


def entries(form):
    """all (i, k, l, value) with phi_{ikl} != 0 (full antisymmetric tensor), exact."""
    out = []
    for t, v in form.items():
        for p in itertools.permutations(range(3)):
            idx = tuple(t[q] for q in p); out.append((idx, v * perm_sign(p)))
    return out


def exact_beta():
    """BETA[i][j][a][b][d] (Q3) with B_ij(c) = sum_abd BETA c_a c_b c_d, B_ij = (1/144) eps phi_i.. phi_j.. phi... (doc 131 hitchin)."""
    ent = [entries(f) for f in EXB]
    look = [dict() for _ in range(7)]
    for d in range(7):
        for idx, v in ent[d]: look[d][idx] = v
    beta = {}
    for a in range(7):
        for (i, k, l), va in ent[a]:
            for b in range(7):
                for (jj, m, n), vb in ent[b]:
                    used = (k, l, m, n)
                    if len(set(used)) < 4: continue
                    rest = tuple(sorted(set(range(7)) - set(used)))
                    for d in range(7):
                        for pr in itertools.permutations(rest):
                            vd = look[d].get(pr)
                            if vd is None: continue
                            sg = perm_sign((k, l, m, n) + pr)
                            key = (i, jj, a, b, d)
                            beta[key] = beta.get(key, Q3(0)) + va * vb * vd * Fr(sg, 144)
    return {k: v for k, v in beta.items() if not v.iszero()}


EBETA = exact_beta()
BETA = np.zeros((7, 7, 7, 7, 7))
for (i, jj, a, b, d), v in EBETA.items(): BETA[i, jj, a, b, d] = float(v)


def Bmat(c): return np.einsum('ijabd,...a,...b,...d->...ij', BETA, c, c, c, optimize=True)


def logvol(c):
    s, ld = np.linalg.slogdet(Bmat(c)); return ld / 9.0, s


def dlogvol_exact(c):
    """analytic derivative: d log Vol = (1/9) tr(B^-1 dB), dB from the trilinear form (finite differences not used)."""
    Bi = np.linalg.inv(Bmat(c))
    dB = (np.einsum('ijabd,b,d->aij', BETA, c, c) + np.einsum('ijabd,a,d->bij', BETA, c, c) + np.einsum('ijabd,a,b->dij', BETA, c, c))
    return np.einsum('ji,aij->a', Bi, dB) / 9.0


def dlogvol_fd(c, h=1e-5):
    out = np.zeros(7)
    for a in range(7):
        e = np.zeros(7); e[a] = h
        out[a] = (8 * (logvol(c + e)[0] - logvol(c - e)[0]) - (logvol(c + 2 * e)[0] - logvol(c - 2 * e)[0])) / (12 * h)
    return out


def standard(): return np.array([1.0, 1, 1, 1, 0, 0, 0])


def rand_point(r=rng):
    return np.r_[r.uniform(0.6, 1.6, 4), r.normal(0, 0.15, 3)]


def exact_B(c):
    B = [[Q3(0) for _ in range(7)] for _ in range(7)]
    for (i, jj, a, b, d), v in EBETA.items():
        if c[a] == 0 or c[b] == 0 or c[d] == 0: continue
        B[i][jj] = B[i][jj] + v * (c[a] * c[b] * c[d])
    return B


def exact_det(A):
    A = [[x for x in row] for row in A]; n = len(A); det = Q3(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if not A[r][col].iszero()), None)
        if piv is None: return Q3(0)
        if piv != col: A[col], A[piv] = A[piv], A[col]; det = -det
        det = det * A[col][col]; inv = A[col][col].inv()
        for r in range(col + 1, n):
            if A[r][col].iszero(): continue
            f = A[r][col] * inv
            A[r] = [A[r][k] - f * A[col][k] for k in range(n)]
    return det


def exact_f(c): return exact_det(exact_B([Q3(x) if not isinstance(x, Q3) else x for x in c]))


def rand_rational(r):
    return [Fr(int(r.integers(6, 16)), 10) for _ in range(4)] + [Fr(int(r.integers(-2, 3)), 10) for _ in range(3)]


# ---------------- U0: consistency with doc 131 ----------------
def U0():
    inv_err = float(np.abs(P @ BAS - BAS).max())
    rank = int(np.linalg.matrix_rank(BAS)); rankP = int(np.linalg.matrix_rank(P, tol=1e-9))
    hj = j.hitchin(j.phi_of()); Bc = Bmat(standard()); g = Bc / np.linalg.det(Bc) ** (1 / 9)
    errs = []
    for _ in range(5):
        c = rand_point(); phi = np.einsum('a,aijk->ijk', c, FORMS)
        errs.append(abs(math.exp(logvol(c)[0]) - j.hitchin(phi)["vol"]))
    dv = []
    for _ in range(4):
        P0 = rng.uniform(0.5, 2); Pv = rng.uniform(0.5, 2, 3)
        dv.append(abs(math.exp(logvol(np.r_[P0, Pv, 0, 0, 0])[0]) - (P0 ** 4 * np.prod(Pv)) ** (1 / 3)))
    ex = exact_f([1, 1, 1, 1, 0, 0, 0])
    ok = inv_err < 1e-12 and rank == 7 and rankP == 7 and np.abs(g - hj["g"]).max() < 1e-10 and max(errs) < 1e-10 and max(dv) < 1e-10 and ex == Q3(1)
    return dict(basis=NAMES, basis_invariance_err=inv_err, basis_rank=rank, untwisted_b3=rankP, metric_vs_doc131=float(np.abs(g - hj["g"]).max()),
                vol_vs_doc131_hitchin_max_err=max(errs), diag_slice_formula_err=max(dv), exact_detB_standard=repr(ex), n_beta_entries=len(EBETA), pass_=bool(ok))


# ---------------- U1 continuous ----------------
def lie_algebra(pts, grad, tol):
    rows = [np.r_[np.outer(grad(c), c).ravel(), -1.0] for c in pts]       # sum_ab X_ab (dlogVol)_a c_b = const
    A = np.array(rows); u, s, vh = np.linalg.svd(A)
    r = int((s > tol * s[0]).sum()); N = vh[r:].T
    return N, s


def U1_continuous(npts=40, npts_supp=160):
    out = {}
    for label, n in (("registered_40", npts), ("supplementary_160", npts_supp)):
        pts = [rand_point() for _ in range(n)]
        Nfd, sfd = lie_algebra(pts, dlogvol_fd, 1e-7)
        Nex, sex = lie_algebra(pts, dlogvol_exact, 1e-10)
        # same subspace?
        Qa, _ = np.linalg.qr(Nfd[:49]); Qb, _ = np.linalg.qr(Nex[:49])
        same = bool(Nfd.shape[1] == Nex.shape[1] and np.linalg.norm(Qa - Qb @ (Qb.T @ Qa)) < 1e-5)
        # orthonormal basis of the algebra (49-dim parts); max over unit elements of the T0<->T1 entries = norm of the projection
        mixT01 = float(max(np.linalg.norm(Qb[1 * 7 + 0]), np.linalg.norm(Qb[0 * 7 + 1])))        # X[1,0] and X[0,1] rows
        moveT0 = float(max(np.linalg.norm(Qb[r * 7 + 0]) for r in range(1, 7)))                  # X[r,0], r != 0
        out[label] = dict(n_points=n, n_unknowns=50, dim_fd=int(Nfd.shape[1]), dim_exact=int(Nex.shape[1]), same_subspace=same,
                          max_T0_T1_mixing=float(mixT01), max_T0_moved_into_other_directions=float(moveT0),
                          smallest_singular_values_exact=sex[-12:].tolist(), N=Nex)
    sup = out["supplementary_160"]; N = sup.pop("N"); out["registered_40"].pop("N")
    Q, _ = np.linalg.qr(N[:49])
    # control: the geometric scalings (torus i by s_i, x7 by t) must lie in the algebra.  weights on (ReOm, J1,J2,J3,K12,K23,K13)
    ctrl = {}
    for name, w in (("torus1", [1, 2, 0, 0, 1, 0, 1]), ("torus2", [1, 0, 2, 0, 1, 1, 0]), ("torus3", [1, 0, 0, 2, 0, 1, 1]), ("x7", [0, 1, 1, 1, 1, 1, 1])):
        e = np.diag(np.array(w, float)).ravel(); e /= np.linalg.norm(e); ctrl[name] = float(np.linalg.norm(e - Q @ (Q.T @ e)))
    # the algebra: centraliser of S3 in gl(7) acting on 3-forms should be gl(3) (+) gl(1) = 10 dims; check by building it
    Rs = []
    for A3 in np.eye(9).reshape(9, 3, 3):
        M = np.zeros((7, 7))
        # torus k -> torus l with the intertwiner R_kl between the (rotated) S3 reps of the tori
        for k in range(3):
            for l in range(3):
                if A3[l, k]: M[2 * l:2 * l + 2, 2 * k:2 * k + 2] = intertwiner(k, l)
        Rs.append(M)
    m7 = np.zeros((7, 7)); m7[6, 6] = 1; Rs.append(m7)
    geo = []
    for M in Rs:
        Xp = induced_infinitesimal(M); e = Xp.ravel(); geo.append(float(np.linalg.norm(e - Q @ (Q.T @ e))))
    ok = (sup["same_subspace"] and sup["dim_fd"] == sup["dim_exact"] and max(ctrl.values()) < 1e-6)
    return dict(runs=out, control_geometric_scalings_residual=ctrl, centraliser_gl3_gl1_residuals=geo, centraliser_dim=len(Rs),
                algebra_equals_centraliser=bool(sup["dim_exact"] == 10 and max(geo) < 1e-6),
                note_registered_40=("40 points give 40 scalar equations for 50 unknowns, so the registered 40-point system has nullity >= 10 "
                                    "by construction; the 160-point supplementary run is the informative one (disclosed)."),
                pass_=bool(ok))


def intertwiner(k, l):
    """2x2 map torus k -> torus l commuting with the S3 action (refl at angle a_k + m pi/3 on torus k)."""
    a = j.STACK0
    return j.rot(a[l] - a[k])


def induced_infinitesimal(M, eps=1e-6):
    """X on period coefficients with (1 + eps M) acting on T7 -> pull-back on the 7 invariant forms (coefficient convention)."""
    Bp = np.linalg.pinv(BAS)
    A1 = j.action3(np.eye(7) + eps * M); A2 = j.action3(np.eye(7) - eps * M)
    return Bp @ ((A1 - A2) / (2 * eps)) @ BAS


# ---------------- U1 discrete ----------------
def signed_perm_screen(pts, tol=1e-9):
    base = np.array([logvol(c)[0] for c in pts])
    perms = np.array(list(itertools.permutations(range(7))))
    signs = np.array(list(itertools.product([1, -1], repeat=7)), float)
    surv = []; npts = len(pts)
    for s in signs:
        cand = np.zeros((len(perms), npts, 7))
        for a in range(7):
            cand[np.arange(len(perms))[:, None], np.arange(npts)[None, :], perms[:, a][:, None]] = s[a] * pts[None, :, a]
        sg, ld = np.linalg.slogdet(Bmat(cand))
        diff = ld / 9.0 - base[None, :]
        okm = (np.ptp(diff, axis=1) < tol) & np.all(sg != 0, axis=1)
        for idx in np.where(okm)[0]: surv.append((perms[idx].tolist(), s.astype(int).tolist()))
    return surv


def mat_of(perm, s):
    M = np.zeros((7, 7))
    for a in range(7): M[perm[a], a] = s[a]
    return M


def exact_ratio_const(M, rpts):
    """exact: f(M p) f(q) == f(M q) f(p) for all pairs (f = det B, degree 21), i.e. Vol o M = const * Vol."""
    Mi = [[int(M[r, c]) for c in range(7)] for r in range(7)]
    vals = []
    for p in rpts:
        Mp = [sum(Mi[r][c] * p[c] for c in range(7)) for r in range(7)]
        vals.append((exact_f(Mp), exact_f(p)))
    ok = all((vals[k][0] * vals[0][1]) == (vals[0][0] * vals[k][1]) for k in range(1, len(vals)))
    ratio = vals[0][0] / vals[0][1]
    return bool(ok), ratio


def U1_discrete():
    t = time.time()
    pts = np.array([rand_point() for _ in range(3)])
    surv = signed_perm_screen(pts)
    secs = time.time() - t
    pts20 = [rand_point() for _ in range(20)]
    r = np.random.default_rng(7); rpts = [rand_rational(r) for _ in range(3)]
    rec = []
    for perm, s in surv:
        M = mat_of(perm, s)
        d = [logvol(M @ c)[0] - logvol(c)[0] for c in pts20]
        ex_ok, ratio = exact_ratio_const(M, rpts)
        img0 = int(np.nonzero(M[:, 0])[0][0]); img1 = int(np.nonzero(M[:, 1])[0][0])
        rec.append(dict(perm=perm, signs=s, recheck20_spread=float(np.ptp(d)), exact_ok=ex_ok, exact_detB_ratio=repr(ratio),
                        T0_maps_to=NAMES[img0], T1_maps_to=NAMES[img1]))
    num_ok = [x for x in rec if x["recheck20_spread"] < 1e-9]
    ex_ok = [x for x in rec if x["exact_ok"]]
    swap23 = [x for x in ex_ok if x["perm"][2] == 3 and x["perm"][3] == 2]
    exch = [x for x in ex_ok if x["T0_maps_to"] != NAMES[0]]
    t0t1 = [x for x in ex_ok if x["T0_maps_to"] == NAMES[1]]
    return dict(n_candidates=645120, n_screen_survivors=len(surv), n_confirmed_numeric20=len(num_ok),
                n_confirmed_exact=len(ex_ok), n_tori23_swaps=len(swap23), n_moving_T0=len(exch), n_T0_to_T1=len(t0t1), survivors=rec,
                two_ways_agree=bool(len(num_ok) == len(ex_ok) == len(surv)), screen_seconds=round(secs, 1),
                pass_=bool(len(num_ok) == len(ex_ok) == len(surv) and len(swap23) > 0))


def U1_normaliser():
    """doc 135 normaliser maps (48), their action on the 7 periods; control: the 24 tori-2/3 swaps."""
    import slice135 as s135
    els = s135.normaliser()
    Bp = np.linalg.pinv(BAS)
    out = []; r11 = np.random.default_rng(11); rpts = [rand_rational(r11) for _ in range(3)]
    for M in els:
        A3 = j.action3(M); C = Bp @ A3 @ BAS
        closure = float(np.abs(A3 @ BAS - BAS @ C).max())
        Cr = np.round(C, 9)
        pts = [rand_point() for _ in range(5)]
        spread = float(np.ptp([logvol(C @ c)[0] - logvol(c)[0] for c in pts]))
        is_sp = bool(np.allclose(np.abs(Cr).sum(0), 1) and np.allclose(np.abs(Cr).sum(1), 1) and np.allclose(np.abs(Cr), np.round(np.abs(Cr))))
        ex = exact_ratio_const(np.round(C), rpts)[0] if is_sp else None
        out.append(dict(C=Cr.tolist(), closure=closure, vol_spread=spread, signed_perm=is_sp, exact_ok=ex,
                        swaps_J2_J3=bool(abs(Cr[3, 2]) == 1 and abs(Cr[2, 3]) == 1), T0_image=Cr[:, 0].tolist()))
    n_sw = sum(o["swaps_J2_J3"] for o in out)
    distinct = len({json.dumps(o["C"]) for o in out})
    moving = [o for o in out if abs(abs(o["T0_image"][0]) - 1) > 1e-9 or max(abs(x) for x in o["T0_image"][1:]) > 1e-9]
    ok = len(els) == 48 and n_sw == 24 and max(o["closure"] for o in out) < 1e-9 and max(o["vol_spread"] for o in out) < 1e-9 \
        and all(o["exact_ok"] for o in out if o["signed_perm"])
    return dict(n_normaliser=len(els), n_tori23_swaps=n_sw, n_distinct_period_maps=distinct, all_signed_perms=bool(all(o["signed_perm"] for o in out)),
                n_moving_T0=len(moving), n_T0_to_T1=sum(1 for o in out if abs(o["T0_image"][1]) > 1e-9),
                max_closure=max(o["closure"] for o in out), max_vol_spread=max(o["vol_spread"] for o in out),
                distinct_maps=sorted({json.dumps(o["C"]) for o in out}), pass_=bool(ok))


# ---------------- supplementary invariant: direction degree (covers every linear map) ----------------
def degree_numeric(c, v, N=64, r=1.0):
    ts = r * np.exp(2j * np.pi * np.arange(N) / N)
    vals = np.array([np.linalg.det(Bmat(c[None, :] + t * v[None, :])[0].astype(complex)) for t in ts]) if False else None
    Bs = np.array([np.einsum('ijabd,a,b,d->ij', BETA, c + t * v, c + t * v, c + t * v) for t in ts])
    vals = np.linalg.det(Bs)
    co = np.fft.fft(vals) / N                      # co[k] = coefficient of t^k * r^k (t = r e^{-...}); magnitudes suffice
    mag = np.abs(co) / np.abs(co).max()
    return int(max(k for k in range(N) if mag[k] > 1e-9)), mag[:24].tolist()


def degree_exact(c, v):
    """exact degree of t -> det B(c + t v) via forward differences at t = 0..22 (degree <= 21)."""
    vals = []
    for t in range(23):
        vals.append(exact_f([Q3(c[a]) + Q3(v[a]) * t for a in range(7)]))
    diffs = vals; deg = 0
    for k in range(1, 23):
        diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
        if any(not d.iszero() for d in diffs): deg = k
    return deg


def U_degree():
    r = np.random.default_rng(5)
    rows = {}
    for a in range(7):
        v = np.zeros(7); v[a] = 1
        dn = []; de = []
        for _ in range(2):
            cr = rand_rational(r); c = np.array([float(x) for x in cr])
            dn.append(degree_numeric(c, v)[0]); de.append(degree_exact(cr, [int(x) for x in v]))
        rows[NAMES[a]] = dict(numeric=dn, exact=de)
    agree = all(rw["numeric"] == rw["exact"] for rw in rows.values())
    d0 = rows[NAMES[0]]["exact"][0]; d1 = rows[NAMES[1]]["exact"][0]
    return dict(per_direction=rows, deg_T0=d0, deg_T1=d1, two_ways_agree=bool(agree), T0_T1_distinguished=bool(d0 != d1),
                reading="the degree of det B along a direction is unchanged by any linear map preserving Vol7 up to a constant; "
                        "different degrees mean that, within linear maps of the untwisted periods, a map sending the T0 line to the T1 line (scaled or not) would contradict the invariant", pass_=bool(agree))


def main():
    t0 = time.time(); res = {"originator": "Shawn Dykes", "criteria_commit": "7f6b710"}
    res["U0"] = U0(); print("U0", res["U0"]["pass_"], round(time.time() - t0), flush=True)
    res["U1_continuous"] = U1_continuous(); print("U1c", res["U1_continuous"]["runs"]["supplementary_160"]["dim_exact"], round(time.time() - t0), flush=True)
    res["U1_normaliser"] = U1_normaliser(); print("U1n", res["U1_normaliser"]["n_normaliser"], round(time.time() - t0), flush=True)
    res["U1_discrete"] = U1_discrete(); print("U1d", res["U1_discrete"]["n_confirmed_exact"], round(time.time() - t0), flush=True)
    res["U_degree_supplementary"] = U_degree(); print("Udeg", res["U_degree_supplementary"]["deg_T0"], res["U_degree_supplementary"]["deg_T1"], round(time.time() - t0), flush=True)
    sv = {json.dumps(mat_of(x["perm"], x["signs"]).tolist()) for x in res["U1_discrete"]["survivors"]}
    nm = [json.dumps(np.round(np.array(json.loads(q))).tolist()) for q in res["U1_normaliser"]["distinct_maps"]]
    res["control_normaliser_maps_in_survivors"] = dict(n_distinct=len(nm), n_found_among_signed_perm_survivors=sum(q in sv for q in nm),
                                                       pass_=bool(all(q in sv for q in nm)))
    c = res["U1_continuous"]["runs"]["supplementary_160"]
    cand = res["U1_discrete"]["n_T0_to_T1"] + res["U1_normaliser"]["n_T0_to_T1"] + int(c["max_T0_T1_mixing"] > 1e-8)
    res["U2"] = dict(n_candidates_exchanging_T0_T1=cand, reached=bool(cand > 0), selection=None if cand else False,
                     note="U2 (fixed set = slice, invariant integral flux) applies only to maps exchanging T0 and T1; the count of such maps found is reported in n_candidates_exchanging_T0_T1")
    allp = all(res[k]["pass_"] for k in ("U0", "U1_continuous", "U1_normaliser", "U1_discrete", "U_degree_supplementary", "control_normaliser_maps_in_survivors"))
    res["outcome"] = ("NOT_FOUND_WITHIN_TESTED_FRAMEWORKS" if cand == 0 else "CANDIDATE_FOR_U2") if allp else "UNDETERMINED"
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "duality138b.json"), "w"), indent=1, default=str)
    reg = res["U1_continuous"]["runs"]["registered_40"]; d = res["U1_discrete"]; n = res["U1_normaliser"]; g = res["U_degree_supplementary"]
    lines = ["doc 138b part U - duality search (originator: Shawn Dykes)",
             f"U0 basis/volume consistency with doc 131: {res['U0']['pass_']} (vol err {res['U0']['vol_vs_doc131_hitchin_max_err']:.1e}, exact det B(standard) = {res['U0']['exact_detB_standard']})",
             f"U1 continuous registered 40 pts: dim fd {reg['dim_fd']} exact {reg['dim_exact']} (underdetermined by construction: 40 eqs, 50 unknowns)",
             f"U1 continuous supplementary 160 pts: dim fd {c['dim_fd']} exact {c['dim_exact']} same subspace {c['same_subspace']}; = centraliser gl(3)+gl(1): {res['U1_continuous']['algebra_equals_centraliser']}; max T0-T1 mixing {c['max_T0_T1_mixing']:.1e}; max T0 moved {c['max_T0_moved_into_other_directions']:.1e}; scalings control {res['U1_continuous']['control_geometric_scalings_residual']}",
             f"U1 doc-135 normaliser: {n['n_normaliser']} maps, {n['n_tori23_swaps']} tori-2/3 swaps, {n['n_distinct_period_maps']} distinct period maps, moving T0 {n['n_moving_T0']}, T0->T1 {n['n_T0_to_T1']}; pass {n['pass_']}",
             f"U1 discrete signed perms (645120): screen survivors {d['n_screen_survivors']}, 20-pt numeric {d['n_confirmed_numeric20']}, exact Q(sqrt3) {d['n_confirmed_exact']}; tori-2/3 swaps {d['n_tori23_swaps']}; moving T0 {d['n_moving_T0']}; T0->T1 {d['n_T0_to_T1']}; agree {d['two_ways_agree']}",
             f"control: doc-135 normaliser period maps found among the signed-perm survivors: {res['control_normaliser_maps_in_survivors']['n_found_among_signed_perm_survivors']}/{res['control_normaliser_maps_in_survivors']['n_distinct']}",
             f"supplementary direction degree of det B: " + "; ".join(f"{k} {v['exact']}" for k, v in g['per_direction'].items()) + f"; numeric=exact {g['two_ways_agree']}",
             f"U2 candidates {cand}; outcome {res['outcome']}; {res['seconds']} s"]
    open(os.path.join(HERE, "duality138b_log.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return res


if __name__ == "__main__":
    main()
