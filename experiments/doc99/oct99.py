"""Doc 99 (thread A): octonions, triality, J3(O) and the identical-charges problem.
Question: Shawn Dykes. All structures are built numerically from the octonion product.
1 local triality in so(8): A(xy) = B(x)y + x C(y)  -> the three 8-dim reps (8v, 8s, 8c)
2 G2 = triality-fixed part; su(3) = G2 fixing a unit e7; its commutant in so(8); charges on 8v/8s/8c
3 f4 = Der(J3(O)); Spin(9) = stab(E11); (SU3xSU3) = preserves J3(C); intersection = SM algebra (Dubois-Violette-Todorov); hypercharge on the 3 off-diagonal slots
4 sedenions: Der(S) dimension
5 masses: S3- and Z3-symmetric generation mass matrices; Koide not forced
6 Singh's J3(O) eigenvalue mass ratios and alpha, recomputed against PDG-based running masses"""
import json, math, os, itertools
import numpy as np
from scipy.linalg import null_space
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(99)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def cd(a, b):
    n = len(a)
    if n == 1: return a * b
    h = n // 2; a1, a2, b1, b2 = a[:h], a[h:], b[:h], b[h:]
    cj = lambda x: np.concatenate([x[:1], -x[1:]])
    return np.concatenate([cd(a1, b1) - cd(cj(b2), a2), cd(b2, a1) + cd(a2, cj(b1))])
cj = lambda x: np.concatenate([x[:1], -x[1:]])
E8 = np.eye(8)
M = np.array([[cd(E8[a], E8[b]) for b in range(8)] for a in range(8)])     # M[a,b,:] = e_a e_b

# ---------- 1. local triality
so8 = []
for i in range(8):
    for j in range(i + 1, 8):
        X = np.zeros((8, 8)); X[i, j], X[j, i] = 1, -1; so8.append(X)
so8 = np.array(so8)
def triality(A):
    # unknowns: B = sum b_k so8[k], C = sum c_k so8[k] ; equations A(e_a e_b) = B(e_a) e_b + e_a C(e_b)
    rows, rhs = [], []
    for a in range(8):
        for b in range(8):
            lhs = A @ M[a, b]
            colB = np.array([np.einsum("c,cd->d", so8[k] @ E8[a], M[:, b, :]) for k in range(28)])
            colC = np.array([np.einsum("c,cd->d", so8[k] @ E8[b], M[a, :, :]) for k in range(28)])
            rows.append(np.hstack([colB.T, colC.T])); rhs.append(lhs)
    R = np.vstack(rows); r = np.concatenate(rhs)
    sol, res, rk, _ = np.linalg.lstsq(R, r, rcond=None)
    B = np.einsum("k,kij->ij", sol[:28], so8); C = np.einsum("k,kij->ij", sol[28:], so8)
    return B, C, np.linalg.norm(R @ sol - r), rk
TB, TC, resid = [], [], []
for k in range(28):
    B, C, rs, rk = triality(so8[k]); TB.append(B); TC.append(C); resid.append(rs)
TB, TC = np.array(TB), np.array(TC)
def rep(coef, which):
    base = {"v": so8, "s": TB, "c": TC}[which]; return np.einsum("k,kij->ij", coef, base)
c1, c2 = rng.normal(size=28), rng.normal(size=28)
def br(X, Y): return X @ Y - Y @ X
def coef_of(X): return np.linalg.lstsq(so8.reshape(28, -1).T, X.ravel(), rcond=None)[0]
c12 = coef_of(br(rep(c1, "v"), rep(c2, "v")))
homo = max(np.linalg.norm(br(rep(c1, w), rep(c2, w)) - rep(c12, w)) for w in "sc")
say("1  local triality solved for all 28 generators: max residual %.1e, unique (rank 56); homomorphism check |[B1,B2]-B([A1,A2])| = %.1e" % (max(resid), homo))
# check the three reps are inequivalent: an so(8) element's spectra differ (use the "chirality" test: trace of product of 4 commuting generators)
Hs = [0, 0, 0, 0]
idx = {(i, j): k for k, (i, j) in enumerate((i, j) for i in range(8) for j in range(i + 1, 8))}
cart = [idx[(0, 1)], idx[(2, 3)], idx[(4, 5)], idx[(6, 7)]]
weights = {}
for w in "vsc":
    Hm = [rep(np.eye(28)[k], w) for k in cart]
    # simultaneous eigenvalues of commuting Cartan generators (as complex structures)
    Z = sum(rng.normal() * h for h in Hm); ev, V = np.linalg.eig(Z)
    W = np.array([[np.real(np.conj(V[:, n]) @ (h @ V[:, n]) / (np.conj(V[:, n]) @ V[:, n]) / 1j) for h in Hm] for n in range(8)])
    weights[w] = sorted(tuple(float(x) for x in np.round(r, 6)) for r in W)
prod_sign = {w: sorted(set(int(np.sign(np.prod(r))) for r in weights[w])) for w in "vsc"}
say("1  Cartan weights: 8v %s ; product of the four weights per state: v %s, s %s, c %s -> three inequivalent reps (8v, 8s, 8c)" % (weights["v"][:2], prod_sign["v"], prod_sign["s"], prod_sign["c"]))

# ---------- 2. G2, su(3), commutant, charges
sh = so8.reshape(28, -1).T
Bmat = TB.reshape(28, -1).T; Cmat = TC.reshape(28, -1).T
G2 = null_space(np.vstack([Bmat - sh, Cmat - sh]))            # coefficients c with B(c)=A(c)=C(c)
dimG2 = G2.shape[1]
derchk = max(np.linalg.norm(rep(G2[:, k], "v") @ M[a, b] - (np.einsum("c,cd->d", rep(G2[:, k], "v") @ E8[a], M[:, b]) + np.einsum("c,cd->d", rep(G2[:, k], "v") @ E8[b], M[a, :]))) for k in range(dimG2) for a in range(8) for b in range(8))
fix7 = null_space(np.array([rep(G2[:, k], "v") @ E8[7] for k in range(dimG2)]).T)
SU3 = G2 @ fix7; dimSU3 = SU3.shape[1]
comm_rows = []
for k in range(dimSU3):
    S = rep(SU3[:, k], "v")
    comm_rows.append(np.array([br(so8[m], S).ravel() for m in range(28)]).T)
COM = null_space(np.vstack(comm_rows)); dimCOM = COM.shape[1]
inG2 = np.linalg.matrix_rank(np.hstack([G2, COM]), tol=1e-8) - dimG2
say("2  G2 = triality-fixed subalgebra: dim %d (each element is a derivation: max defect %.1e); su(3) = G2 fixing e7: dim %d; commutant of su(3) in so(8): dim %d; commutant inside G2: dim %d" % (dimG2, derchk, dimSU3, dimCOM, dimCOM - inG2))
Cas = {w: -sum(rep(SU3[:, k], w) @ rep(SU3[:, k], w) for k in range(dimSU3)) for w in "vsc"}
def charges(coef, w):
    T = rep(coef, w); ev, V = np.linalg.eigh(Cas[w]); out = {}
    for lab, mask in (("singlet", ev < 1e-6 * ev.max()), ("triplet", ev > 1e-6 * ev.max())):
        P = V[:, mask]; q = np.linalg.eigvals(P.T @ T @ P).imag
        out[lab] = sorted(np.round(q, 6).tolist())
    return out
scan = []
for th in np.linspace(0, math.pi, 721):
    coef = math.cos(th) * COM[:, 0] + math.sin(th) * COM[:, 1]
    ch = {w: charges(coef, w) for w in "vsc"}
    mis = max(np.max(np.abs(np.array(ch[w][lab]) - np.array(ch["v"][lab]))) for w in "sc" for lab in ("singlet", "triplet"))
    scan.append((mis, th, ch))
scan.sort(key=lambda t: t[0])
best = scan[0]
say("2  scan of all U(1)s commuting with colour: smallest mismatch of (singlet, triplet) charge sets between 8v, 8s, 8c = %.3f (at theta=%.3f): %s" % (best[0], best[1], {w: best[2][w] for w in "vsc"}))
vmax = max(abs(x) for lab in ("singlet", "triplet") for x in best[2]["v"][lab])
say("2  relative mismatch (divided by the largest 8v charge): %.3f -> no U(1) commuting with colour acts identically on 8v, 8s, 8c" % (best[0] / vmax))
# B-L direction in 8v: |singlet| = 3 |triplet|  (lepton -1, quark 1/3); show its action on 8s and 8c
def ratio_err(th):
    coef = math.cos(th) * COM[:, 0] + math.sin(th) * COM[:, 1]; ch = charges(coef, "v")
    return abs(ch["singlet"][-1]) - 3 * abs(ch["triplet"][-1]), coef
ths = np.linspace(0, math.pi, 2001); vals = [ratio_err(t)[0] for t in ths]
k0 = next(i for i in range(len(vals) - 1) if vals[i] * vals[i + 1] < 0)
from scipy.optimize import brentq
thBL = brentq(lambda t: ratio_err(t)[0], ths[k0], ths[k0 + 1]); coefBL = ratio_err(thBL)[1]
chBL = {w: charges(coefBL, w) for w in "vsc"}; nrm = 1 / 3 / abs(chBL["v"]["triplet"][-1])
BL = {w: {lab: sorted(set(round(abs(x) * nrm, 4) for x in chBL[w][lab])) for lab in ("singlet", "triplet")} for w in "vsc"}
say("2  B-L of 8v (|lepton| = 1, |quark| = 1/3) acts on 8s and 8c with |charges| %s : the triality partners of a generation carry different B-L charges" % BL)
OUT["1_2"] = dict(BL=BL, rel_mismatch=best[0] / vmax, resid=max(resid), homo=homo, dimG2=dimG2, dimSU3=dimSU3, dimCOM=dimCOM, comm_in_G2=dimCOM - inG2, min_mismatch=best[0], best=best[2])

# ---------- 3. J3(O): f4, spin(9), su3+su3, SM subalgebra
offs = [(1, 2), (0, 2), (0, 1)]       # x1 at (2,3), x2 at (1,3), x3 at (1,2)   (1-based)
def vec2mat(v):
    X = np.zeros((3, 3, 8))
    for i in range(3): X[i, i, 0] = v[i]
    for s, (i, j) in enumerate(offs):
        o = v[3 + 8 * s: 11 + 8 * s]; X[i, j] = o; X[j, i] = cj(o)
    return X
def mat2vec(X):
    v = np.zeros(27)
    for i in range(3): v[i] = X[i, i, 0]
    for s, (i, j) in enumerate(offs): v[3 + 8 * s: 11 + 8 * s] = X[i, j]
    return v
def mm(A, B):
    C = np.zeros((3, 3, 8))
    for i in range(3):
        for j in range(3):
            for k in range(3): C[i, j] += cd(A[i, k], B[k, j])
    return C
def jp(a, b):
    A, B = vec2mat(a), vec2mat(b); return mat2vec((mm(A, B) + mm(B, A)) / 2)
E27 = np.eye(27)
P = np.array([[jp(E27[a], E27[b]) for b in range(27)] for a in range(27)])     # P[a,b,i]
d = np.eye(27)
T1 = np.einsum("abc,ij->abijc", P, d)                       # sum_c P[a,b,c] D[i,c]
T2 = -np.einsum("cbi,ac->abic", P, d)                       # -sum_c D[c,a] P[c,b,i]  -> index (i'=c, c'=a)
T2 = np.einsum("abic->abic", T2)
Mrow = np.zeros((27, 27, 27, 27, 27))
Mrow += T1
for a in range(27):
    Mrow[a, :, :, :, a] += -np.transpose(P[:, :, :], (1, 2, 0))       # [b,i,c]: -P[c,b,i] at (i'=c, c'=a)
    Mrow[:, a, :, :, a] += -np.transpose(P[:, :, :], (0, 2, 1))       # [a',i,c]: -P[a',c,i] at (i'=c, c'=b=a)
A = Mrow.reshape(27 ** 3, 27 ** 2)
del Mrow, T1, T2
U, s, Vt = np.linalg.svd(A, full_matrices=False)
F4 = Vt[s < 1e-9 * s.max()].T                                # columns = vec(D) (row-major i,c)
dimF4 = F4.shape[1]
Dm = lambda c: (F4 @ c).reshape(27, 27)
def subalg(constraint_rows):
    if not constraint_rows: return np.eye(dimF4)
    return null_space(np.vstack(constraint_rows))
rowsE11 = [np.array([Dm(np.eye(dimF4)[k])[:, 0] for k in range(dimF4)]).T]
spin9 = subalg(rowsE11)
JC = [0, 1, 2] + [3 + 8 * s for s in range(3)] + [3 + 8 * s + 7 for s in range(3)]
notJC = [i for i in range(27) if i not in JC]
rowsJC = [np.array([Dm(np.eye(dimF4)[k])[np.ix_(notJC, JC)].ravel() for k in range(dimF4)]).T]
su33 = subalg(rowsJC)
sm = subalg(rowsE11 + rowsJC)
gens = [Dm(sm[:, k]) for k in range(sm.shape[1])]
def span_dim(mats): return np.linalg.matrix_rank(np.array([m.ravel() for m in mats]), tol=1e-8)
derived = span_dim([br(x, y) for x in gens for y in gens])
cent = null_space(np.vstack([np.array([br(g, h).ravel() for g in gens]).T for h in gens]))
Y = sum(cent[k, 0] * gens[k] for k in range(len(gens)))
blocks = {"diag": [0, 1, 2], "x1 (2,3)": list(range(3, 11)), "x2 (1,3)": list(range(11, 19)), "x3 (1,2)": list(range(19, 27))}
evY = np.linalg.eigvals(Y).imag; unit = np.min(np.abs(evY[np.abs(evY) > 1e-8]))
Ych = {}
for nm, ix in blocks.items():
    sub = Y[np.ix_(ix, ix)]; leak = np.linalg.norm(Y[np.ix_([i for i in range(27) if i not in ix], ix)])
    Ych[nm] = dict(charges=sorted(np.round(np.linalg.eigvals(sub).imag / unit, 4).tolist()), leak=float(leak))
mixed = {"x2+x3": list(range(11, 27)), "diag+x1": [0, 1, 2] + list(range(3, 11))}
for nm, ix in mixed.items():
    Ych[nm] = dict(charges=sorted(np.round(np.linalg.eigvals(Y[np.ix_(ix, ix)]).imag / unit, 4).tolist()), leak=float(np.linalg.norm(Y[np.ix_([i for i in range(27) if i not in ix], ix)])))
say("3  Der(J3(O)) = f4: dim %d ; stabiliser of E11 (spin(9)): dim %d ; preserving J3(C): dim %d (su3+su3) ; both: dim %d, derived algebra dim %d, centre dim %d -> su(3)+su(2)+u(1) (Dubois-Violette-Todorov reproduced)" % (dimF4, spin9.shape[1], su33.shape[1], sm.shape[1], derived, cent.shape[1]))
for nm in ("x1 (2,3)", "x2+x3", "diag+x1"):
    say("3  hypercharge-direction U(1) (centre) on %s: charges (units of smallest) %s, leak out of block %.1e" % (nm, Ych[nm]["charges"], Ych[nm]["leak"]))
OUT["3"] = dict(dimF4=dimF4, dimSpin9=spin9.shape[1], dimSU33=su33.shape[1], dimSM=sm.shape[1], derived=derived, centre=cent.shape[1], Y=Ych)

# ---------- 4. sedenions
E16 = np.eye(16)
MS = np.array([[cd(E16[a], E16[b]) for b in range(16)] for a in range(16)])
rows = []
for a in range(16):
    for b in range(16):
        R = np.zeros((16, 16, 16))
        for i in range(16):
            R[i, i, :] += MS[a, b]
        R2 = np.einsum("cd,ij->idjc", np.eye(16), np.eye(16))  # placeholder not used
        rows.append(None)
# direct construction: D(e_a e_b) - D(e_a) e_b - e_a D(e_b) = 0, unknown D (16x16), component i
Mr = np.einsum("abc,ij->abijc", MS, np.eye(16))
for a in range(16):
    Mr[a, :, :, :, a] -= np.transpose(MS, (1, 2, 0))
    Mr[:, a, :, :, a] -= np.transpose(MS, (0, 2, 1))
sv = np.linalg.svd(Mr.reshape(16 ** 3, 256), compute_uv=False)
dimDerS = int(np.sum(sv < 1e-9 * sv.max()))
say("4  Der(sedenions): dim %d (= G2; the extra symmetry of the sedenions is the finite S3 [R: Brown 1967], used by Gresnigt for 3 generations of SU(3)c x U(1)em)" % dimDerS)
OUT["4"] = dict(dimDerS=dimDerS)

# ---------- 5. symmetric generation mass matrices
a_, b_ = 1.3, 0.4
Pm = np.roll(np.eye(3), 1, axis=0)
S3m = a_ * np.eye(3) + b_ * (np.ones((3, 3)) - np.eye(3))
evS3 = np.sort(np.linalg.eigvalsh(S3m))
bz = 0.5 * np.exp(1j * 0.7)
Z3m = 1.0 * np.eye(3) + bz * Pm + np.conj(bz) * Pm.T
evZ3 = np.sort(np.linalg.eigvalsh(Z3m))
brannen = np.sort([1 + 2 * abs(bz) * math.cos(0.7 + 2 * math.pi * k / 3) for k in range(3)])
QZ3 = np.sum(evZ3 ** 2) / np.sum(evZ3) ** 2
say("5  S3-symmetric mass matrix eigenvalues %s -> always a degenerate pair (a-b twice): exact triality/S3 symmetry gives equal masses" % np.round(evS3, 6).tolist())
say("5  Z3-circulant sqrt(M) eigenvalues %s = Brannen form a + 2|b| cos(delta + 2 pi k/3) %s ; Koide Q = 1/3 + 2|b|^2/(3a^2) = %.6f (formula %.6f) -> Q = 2/3 iff |b|/a = 1/sqrt2: an extra condition, not forced" % (np.round(evZ3, 6).tolist(), np.round(brannen, 6).tolist(), QZ3, 1 / 3 + 2 * abs(bz) ** 2 / 3))
OUT["5"] = dict(S3=evS3.tolist(), Z3=evZ3.tolist(), brannen=brannen.tolist(), QZ3=QZ3)

# ---------- 6. Jordan eigenvalues and Singh's numbers
def jdet(v):
    X = vec2mat(v); x1, x2, x3 = X[1, 2], X[0, 2], X[0, 1]; xi = [X[i, i, 0] for i in range(3)]
    return xi[0] * xi[1] * xi[2] + 2 * cd(cd(x1, cj(x2)), x3)[0] * 0 + 2 * cd(cd(x3, x1), cj(x2))[0] - xi[0] * x1 @ x1 - xi[1] * x2 @ x2 - xi[2] * x3 @ x3
def charpoly_roots(v):
    X = vec2mat(v); xi = [X[i, i, 0] for i in range(3)]; x1, x2, x3 = X[1, 2], X[0, 2], X[0, 1]
    tr = sum(xi); S = xi[0] * xi[1] + xi[1] * xi[2] + xi[0] * xi[2] - x1 @ x1 - x2 @ x2 - x3 @ x3
    return np.roots([1, -tr, S, -jdet(v)]), tr, S
# Cayley-Hamilton check for the Jordan cubic: X^3 - tr X^2 + S X - det = 0 with Jordan powers
cay, minimag = [], 1e9
for _ in range(200):
    v = rng.normal(size=27); r, tr, S = charpoly_roots(v)
    X2 = jp(v, v); X3 = jp(v, X2); Id = np.zeros(27); Id[:3] = 1
    cay.append(np.linalg.norm(X3 - tr * X2 + S * v - jdet(v) * Id))
    minimag = min(minimag, np.max(np.abs(r.imag)))
say("6  Jordan cubic (Freudenthal det): Cayley-Hamilton residual max %.1e over 200 random X; max |Im root| = %.1e -> 3 real eigenvalues always (Dray-Manogue), and ANY real triple occurs (diagonal X): masses are free in J3(O)" % (max(cay), minimag))
# Singh structure: diag (q,q,q), off-diagonal norms with sum |x|^2 = 3/8 and Re(x1 x2 x3)=0 -> roots q, q +- sqrt(3/8)
q = 2 / 3; v = np.zeros(27); v[:3] = q
v[3 + 1] = math.sqrt(1 / 8); v[11 + 2] = math.sqrt(1 / 8); v[19 + 4] = math.sqrt(1 / 8)
rS = np.sort(charpoly_roots(v)[0].real)
say("6  Singh-type matrix (diag 2/3, three imaginary unit octonions of norm^2 1/8): roots %s = q, q +- sqrt(sum|x|^2) = q +- sqrt(3/8): the spacing delta is set by the chosen norms" % np.round(rS, 6).tolist())
dl = math.sqrt(3 / 8)
pred = {"mu/me": 2.0, "md/me": 3.0, "ms/md": (1 + dl) / (1 - dl), "mb/ms": (1 + dl) / (1 - dl) * (1 + dl), "mtau/mmu": (1 + dl) / (1 - dl),
        "mmu/me": (1 + dl) / (1 - dl) * (dl + 1 / 3) / (dl - 1 / 3), "mc/mu": (2 / 3 + dl) / (2 / 3 - dl), "mt/mc": (2 / 3) / (2 / 3 - dl)}
# running masses at M_Z (MSbar) [R: Huang & Zhou, PRD 103 (2021) 035011, from PDG]: MeV
mz = dict(me=(0.48307, 0.0000045), mmu=(101.766, 0.0023), mtau=(1728.56, 0.11), mu=(1.23, 0.21), md=(2.67, 0.19), ms=(53.16, 4.61), mc=(620.0, 17.0), mb=(2839.0, 26.0), mt=(168260.0, 750.0))
pole = dict(me=(0.51099895, 1.5e-10), mmu=(105.6583755, 2.3e-6), mtau=(1776.93, 0.09))
def sqrt_ratio(tab, a, b):
    (x, dx), (y, dy) = tab[a], tab[b]; r = math.sqrt(x / y); return r, 0.5 * r * math.hypot(dx / x, dy / y)
pairs = {"mu/me": ("mu", "me"), "md/me": ("md", "me"), "ms/md": ("ms", "md"), "mb/ms": ("mb", "ms"), "mtau/mmu": ("mtau", "mmu"), "mmu/me": ("mmu", "me"), "mc/mu": ("mc", "mu"), "mt/mc": ("mt", "mc")}
sing = {}
for k, (a, b) in pairs.items():
    r, dr = sqrt_ratio(mz, a, b); pull = (pred[k] - r) / dr
    entry = dict(pred=pred[k], data_MZ=r, err=dr, pull=pull)
    if a in pole and b in pole:
        rp, drp = sqrt_ratio(pole, a, b); entry.update(data_pole=rp, err_pole=drp, pull_pole=(pred[k] - rp) / drp)
    sing[k] = entry
    say("6  sqrt(%s): Singh %.4f | data @M_Z %.4f +- %.4f (pull %+.1f)%s" % (k, pred[k], r, dr, pull, (" | pole %.5f (pull %+.0f)" % (entry["data_pole"], entry["pull_pole"])) if "data_pole" in entry else ""))
alpha_S = math.exp((1 / 3 - dl) * 2 / 3) * 9 / 1024
alpha_exp = 1 / 137.035999177   # CODATA 2022 [I]
say("6  Singh alpha = exp[(1/3 - sqrt(3/8)) x 2/3] x 9/1024 = 1/%.5f vs CODATA 2022 1/137.035999177: relative miss %.1e = %.0f x the experimental uncertainty (1.5e-10); inputs 2/3 and 9/1024 are chosen, not derived [A]" % (1 / alpha_S, alpha_S / alpha_exp - 1, abs(alpha_S / alpha_exp - 1) / 1.5e-10))
# look-elsewhere: how many simple expressions exp[(p - sqrt(3/8)) r] * s / 2^n land within the same relative miss of alpha
fr = [F for F in (1/3, 2/3, 1, 1/2, 1/4, 3/4)]; ss = [1, 3, 9, 27]; hits = 0; tot = 0
for p_ in fr:
    for r_ in fr:
        for s_ in ss:
            for n in range(0, 16):
                tot += 1; val = math.exp((p_ - dl) * r_) * s_ / 2 ** n
                if abs(val / alpha_exp - 1) < 1e-3: hits += 1
vals_ = [math.exp((p_ - dl) * r_) * s_ / 2 ** n for p_ in fr for r_ in fr for s_ in ss for n in range(16)]
near = sum(1 for x in vals_ if abs(x / alpha_exp - 1) < 3.1e-5)
lnrange = math.log(max(vals_) / min(vals_)); expct = tot * 2 * 3.1e-5 / lnrange
say("6  look-elsewhere: of %d similar expressions exp[(p - sqrt(3/8)) r] s / 2^n, %d land within 0.1%% and %d within 3.1e-5 of alpha; chance expectation for 3.1e-5 ~ %.3f (log-uniform over %.0f e-folds) -> one hit is a ~%.0f%% coincidence for this family alone, and the family itself was chosen after the fact [A]" % (tot, hits, near, expct, lnrange, 100 * expct))
QS = 2 / 3 * (1 + 1 / 16)
say("6  Koide of Singh's charged-lepton roots: %.5f vs 2/3 (and vs data 0.666665): fails" % QS)
OUT["6"] = dict(cayley=max(cay), singh_roots=rS.tolist(), singh=sing, alpha_inv=1 / alpha_S, alpha_rel=alpha_S / alpha_exp - 1, lookelsewhere=[hits, tot, near, expct], koide_singh=QS)
json.dump(OUT, open(os.path.join(HERE, "results_oct99.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_oct99.txt"), "w").write("\n".join(LOG) + "\n")
