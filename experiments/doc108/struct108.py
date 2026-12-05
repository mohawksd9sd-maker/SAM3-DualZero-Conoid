"""Doc 108: can the docs 95-105 geometry supply doc 107's assumptions (spin 1; quarter-turn phase; SU(2)xU(1); real vacuum; sign)?
Originator of the question: Shawn Dykes. Labels: [D] derived/computed here, [R] literature (verified), [I] measured input,
[A] assumption, [AN] analogy, [C] conjecture, [E] failure, [U] unknown."""
import json, math, os, itertools
import numpy as np
from scipy.optimize import minimize, brentq
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
rng = np.random.default_rng(108)
TAU = 2 * math.pi; W = np.exp(2j * math.pi / 3)
ME, MMU, MTAU, STAU = 0.51099895000, 105.6583755, 1776.93, 0.09   # PDG 2024 [I]

# ---------------- 1. spin 1? ----------------
# 1a anharmonic S3 of the Atiyah-Witten sphere (permutes 0, 1, inf)
mob = {"id": lambda z: z, "1/z": lambda z: 1 / z, "1-z": lambda z: 1 - z, "z/(z-1)": lambda z: z / (z - 1), "1/(1-z)": lambda z: 1 / (1 - z), "(z-1)/z": lambda z: (z - 1) / z}
def to_s2(z):
    if z is None or abs(z) > 1e12: return np.array([0, 0, 1.0])
    d = 1 + abs(z) ** 2; return np.array([2 * z.real / d, 2 * z.imag / d, (abs(z) ** 2 - 1) / d])
def chord(a, b): return np.linalg.norm(to_s2(a) - to_s2(b))
pts = [complex(*rng.normal(size=2)) for _ in range(6)]
iso = {k: max(abs(chord(f(a), f(b)) - chord(a, b)) for a in pts for b in pts) < 1e-9 for k, f in mob.items()}
say("1a anharmonic S3 on the AW sphere (round metric with 0, inf antipodal): isometries = %s -> only the Z2 {id, 1/z} is a rotation; 0, 1, inf are not equidistant (d(0,inf) = %.3f, d(0,1) = %.3f), so the full S3 is not inside SO(3) for that metric [D]"
    % ([k for k, v in iso.items() if v], chord(0j, None), chord(0j, 1 + 0j)))
# conjugate so that 0, 1, inf go to the cube roots of unity: S3 becomes D3 (holomorphic) or C3v (if transpositions are antiholomorphic)
Rz = lambda t: np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1]])
C2x = np.diag([1., -1, -1]); Sv = np.diag([1., -1, 1])               # rotation by pi about x; reflection in the xz plane
def group(gens):
    G = [np.eye(3)]
    while True:
        new = [g @ h for g in G for h in gens if not any(np.allclose(g @ h, k) for k in G)]
        if not new: return G
        for n in new:
            if not any(np.allclose(n, k) for k in G): G.append(n)
D3 = group([Rz(TAU / 3), C2x]); C3v = group([Rz(TAU / 3), Sv])
pts3 = [np.array([math.cos(TAU * k / 3), math.sin(TAU * k / 3), 0]) for k in range(3)]
def perm_of(g): return [int(np.argmin([np.linalg.norm(g @ p - q) for q in pts3])) for p in pts3]
def decomp(G, rep):
    # characters vs A1, A2, E of S3 (classes by permutation cycle type)
    chi = {"A1": lambda p: 1, "A2": lambda p: (1 if sorted(p) == p or len(set(p[i] - i for i in range(3))) == 1 and p != [0, 1, 2] or p in ([1, 2, 0], [2, 0, 1]) else -1), "E": lambda p: 2 if p == [0, 1, 2] else (-1 if p in ([1, 2, 0], [2, 0, 1]) else 0)}
    out = {}
    for name, f in chi.items():
        out[name] = float(round(sum(np.trace(rep(g)) * f(perm_of(g)) for g in G).real / len(G), 6))
    return out
perm_rep = lambda g: np.eye(3)[perm_of(g)].T
vec_rep = lambda g: g
dec = {"permutation of the 3 points": decomp(D3, perm_rep), "spin 1 (vector), holomorphic S3 = D3": decomp(D3, vec_rep), "spin 1 (vector), antiholomorphic transpositions = C3v": decomp(C3v, vec_rep)}
say("1a decompositions into S3 irreps: %s -> holomorphic realisation: spin 1 = A2 + E = permutation x sign (the singlet is ODD under transpositions); antiholomorphic (orientation-reversing) transpositions: spin 1 = A1 + E = permutation exactly [D]" % dec)
# the sign twist is harmless: v -> -P v leaves the mass set and Q unchanged
v = np.sqrt([ME, MMU, MTAU]); P = np.eye(3)[[1, 0, 2]]
Qf = lambda u: (u @ u) / u.sum() ** 2
say("1a the twist acts as v -> -P v: masses permuted (%s), Q unchanged (%.1e): an overall sign of sqrt m is unobservable, so spin 1 is CONSISTENT with S3 permuting generations either way [D]" % (np.allclose(np.sort((-P @ v) ** 2), np.sort(v ** 2)), abs(Qf(-P @ v) - Qf(v))))
OUT["1a"] = dict(iso=iso, dec=dec)
# 1b Z3 alone cannot tell spin 1 from 2+1 or 1+1+1
z3 = {"spin 1 (m = -1, 0, 1)": sorted(np.angle([np.exp(1j * TAU * m / 3) for m in (-1, 0, 1)]).round(6)),
      "isospin 2 + 1 (theta = 2pi/3)": sorted(np.angle([np.exp(1j * TAU / 3), np.exp(-1j * TAU / 3), 1]).round(6)),
      "1+1+1 charges (-1, 0, 1)": sorted(np.angle([W ** -1, 1, W]).round(6)),
      "Z3 regular rep (orbit counting, doc 98/103)": sorted(np.angle([1, W, W ** 2]).round(6))}
same = len(set(tuple(v_) for v_ in z3.values())) == 1
say("1b Z3 eigenvalue sets: all identical = %s -> the Z3 orbit counting of docs 98/103 gives the regular representation, which is the Z3-restriction of spin 1, of 2 + 1 and of 1 + 1 + 1 alike: Z3 cannot decide [D]" % same)
OUT["1b"] = dict(same=same)
# 1c SU(3) route: Weyl group, real structure, principal SO(3)
L = [np.array(m, float) for m in ([[0, 0, 0], [0, 0, -1], [0, 1, 0]], [[0, 0, 1], [0, 0, 0], [-1, 0, 0]], [[0, -1, 0], [1, 0, 0], [0, 0, 0]])]
cas_so3 = -sum(l @ l for l in L)                                  # so(3) = real antisymmetric subalgebra of su(3)
sx, sy, sz = (np.array(m, complex) / 2 for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]))
def emb(s): M = np.zeros((3, 3), complex); M[:2, :2] = s; return M
cas_iso = sum(emb(s) @ emb(s) for s in (sx, sy, sz))
say("1c inside SU(3): the real subgroup SO(3) (commutant of complex conjugation, i.e. of an antiunitary mirror) has Casimir eigenvalues %s on the 3 = s(s+1) with s = 1 (spin 1); the isospin SU(2) x U(1) gives %s (2 + 1) and is not real [D]"
    % (np.round(np.linalg.eigvalsh(cas_so3), 6).tolist(), np.round(np.linalg.eigvalsh(cas_iso).real, 6).tolist()))
weyl = [np.eye(3)[list(p)].T for p in itertools.permutations(range(3))]
lift = [w * (np.linalg.det(w)) if np.linalg.det(w) < 0 else w for w in weyl]   # multiply odd permutations by -1 -> det +1, real
say("1c the Weyl S3 lifts into SU(3) as signed permutations (det %s, real -> inside SO(3)); transpositions have trace %s on the 3, so again spin 1 = permutation x sign, the harmless twist [D]"
    % (sorted(set(float(round(np.linalg.det(w), 6)) for w in lift)), sorted(set(float(round(np.trace(w), 6)) for w in lift if not np.allclose(w, np.eye(3)) and abs(np.trace(w)) > 0.5))))
say("1c BUT in docs 98/103 the three generations are three S3-related conical points (orbit counting), not the 3 of an SU(3): the flag manifold's Weyl group N(T)/T is finite, so no continuous symmetry rotates the generations; the SU(3) indices of SU(3)^3 are colour/L/R, not family. The spin-1 SU(2) is therefore NOT supplied; it is allowed (consistent) but not forced [D/E]")
OUT["1c"] = dict(cas_so3=np.linalg.eigvalsh(cas_so3).tolist(), cas_iso=np.linalg.eigvalsh(cas_iso).real.tolist())

# ---------------- 2. the quarter-turn phase ----------------
def fourier(u):
    return [sum(u[k] * W ** (-j * k) for k in range(3)) / math.sqrt(3) for j in range(3)]
def SD(u): S = u.sum() ** 2 / 3; return S, float(u @ u - S)
def embed(u, phi):
    c0, c1, _ = fourier(u); e = np.exp(1j * phi)
    return np.array([e * math.sqrt(2) * c1.real, e * math.sqrt(2) * c1.imag, c0])
u = rng.normal(size=3); S_, D_ = SD(u)
chk = max(abs(abs(embed(u, ph) @ embed(u, ph)) ** 2 - (S_ ** 2 + D_ ** 2 + 2 * S_ * D_ * math.cos(2 * ph))) for ph in np.linspace(0, 3, 7))
say("2a for a doublet phase phi relative to the singlet: |B|^2 = S^2 + D^2 + 2 S D cos(2 phi) (defect %.1e) -> symmetric under S <-> D for EVERY phi; at fixed N it is minimal at S = D whenever cos(2 phi) < 1. So Koide needs only phi != 0, pi (not exactly a quarter turn); phi = pi/2 is the unique case where the minimum is exactly coherent (B = 0) [D]" % chk)
def run(phi, n=150, diag=None):
    xs = []
    for _ in range(n):
        a2, g1, g2 = abs(rng.normal()) + 0.2, abs(rng.normal()) + 0.05, abs(rng.normal()) + 0.1
        def V(w):
            p = np.exp(1j * np.array(diag)) * w if diag is not None else embed(w, phi)
            N = np.vdot(p, p).real; B2 = abs(p @ p) ** 2
            return -N + a2 * N * N + g1 * B2 + g2 * B2 * B2
        r = min((minimize(V, rng.normal(size=3), method="Nelder-Mead", options=dict(xatol=1e-11, fatol=1e-15, maxiter=20000)) for _ in range(3)), key=lambda r: r.fun)
        s, d = SD(r.x); xs.append(s / (s + d))
    return xs
phis = {"pi/2": math.pi / 2, "pi/3": math.pi / 3, "pi/6": math.pi / 6, "0.3": 0.3, "0": 0.0}
ph_res = {}
for k, ph in phis.items():
    xs = run(ph, 80); ph_res[k] = dict(maxdev=float(max(abs(x - 0.5) for x in xs)), spread=[float(min(xs)), float(max(xs))])
say("2a random SU(2)xU(1) potentials (g1 > 0) at several doublet phases: %s -> Koide (|x - 1/2| tiny) for every phi != 0; phi = 0 leaves x free [D]" % {k: (round(v_["maxdev"], 8), [round(t, 3) for t in v_["spread"]]) for k, v_ in ph_res.items()})
# doc 102: odd N -> periods a = pi/2 (quarter turn), even N -> 0 or pi (in phase)
per = {N: ([math.pi / 2, 3 * math.pi / 2] if N % 2 else [0.0, math.pi]) for N in (2, 3, 4, 5)}
say("2b doc 102 (AW eq. 6.7 constraint N a1' + a2' + a3' = N pi at the middle, a1' = 0, a2' = a3' = a): a = %s -> odd N gives a quarter turn (phi = pi/2: exact coherence and Koide), even N gives 0 or pi (in phase: no constraint). For SU(3), N = 3 is odd [D, given the identification below]" % {N: [round(x, 4) for x in a] for N, a in per.items()})
say("2b the identification needed: the C-field period of the two mirror ends (+0/-0) is the phase of the DOUBLET Fourier mode and the middle period (0) that of the SINGLET [AN/A]. Read instead as phases on the three branches, diag(1, i, i) acting on sqrt m:")
xs_diag = run(None, 80, diag=[0, math.pi / 2, math.pi / 2])
say("2b   branch-phase reading diag(0, pi/2, pi/2): x spread %.3f..%.3f, max |x - 1/2| = %.3f -> fails [D/E]. So the quarter turn comes out only under the Fourier (singlet/doublet) reading" % (min(xs_diag), max(xs_diag), max(abs(x - 0.5) for x in xs_diag)))
OUT["2"] = dict(chk=chk, phases=ph_res, per={str(k): v_ for k, v_ in per.items()}, diag_maxdev=float(max(abs(x - 0.5) for x in xs_diag)))

# ---------------- 3. the other assumptions ----------------
# 3a the symmetry the geometry actually has is the finite S3 (plus the mirror): random S3-invariant potentials
def s3_pot(w, cf):
    S, D = SD(w); c1 = fourier(w)[1]; C3 = (c1 ** 3).real
    N = S + D
    return -N + cf[0] * N * N + cf[1] * S * S + cf[2] * D * D + cf[3] * S * D + cf[4] * C3 * math.sqrt(abs(S) + 1e-30) + cf[5] * C3
xs3 = []
for _ in range(300):
    cf = np.concatenate([[abs(rng.normal()) + 1.0], rng.normal(size=5) * 0.4])
    r = min((minimize(lambda w: s3_pot(w, cf), rng.normal(size=3), method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-10, fatol=1e-14)) for _ in range(3)), key=lambda r: r.fun)
    if np.linalg.norm(r.x) < 50:
        s, d = SD(r.x); xs3.append(s / (s + d))
xs3 = np.array(xs3); f3 = float(np.mean(np.abs(xs3 - 0.5) < 1e-4))
say("3a generic S3-invariant potentials (invariants S, D, Re c1^3; the symmetry the geometry actually supplies): x spread %.2f..%.2f, fraction with |x - 1/2| < 1e-4 = %.3f (%d cases) -> the finite S3 does not force Koide; the continuous SU(2)xU(1) is essential and not supplied [D/E]" % (xs3.min(), xs3.max(), f3, len(xs3)))
say("3a with only an SU(3) acting on a complex 3 the only invariant is N: x is flat (no prediction) [D/E]; with SO(3) but no U(1), Re B is allowed (doc 107: shifts x by ~0.03) [D]")
say("3b sign g1 > 0: nothing in docs 95-105 fixes the sign of the |B|^2 coupling [U]. Mirror-respecting vacuum: the mirror of docs 102/103 exists (each tau_i fixes a branch) but doc 103 showed the junction-free vacuum breaks S3 -> Z2 spontaneously; whether the antiunitary mirror survives is not computed [U/A]")
OUT["3"] = dict(frac=f3, spread=[float(xs3.min()), float(xs3.max())], n=int(len(xs3)))

# ---------------- 4. delta from symmetry breaking ----------------
def prodk(d, r=math.sqrt(2)):
    return np.prod([1 + r * math.cos(d + TAU * k / 3) for k in range(3)])
chkp = max(abs(prodk(d) - (-0.5 + math.sqrt(2) / 2 * math.cos(3 * d))) for d in np.linspace(0, 1, 11))
say("4a on the Koide cone the lowest S3-invariant delta-dependence is det(sqrt M) / (Tr sqrt M)^3 = (-1/2 + (sqrt2/2) cos 3 delta)/27 (defect %.1e): its extrema are delta = 0 (m_e = m_mu) or pi/3 (a negative sqrt m and a degenerate pair) -> the leading breaking term does not give 2/9 [D/E]" % chkp)
# Koide's second relation kappa = det Phi / [Phi]^3 = 1/486 (arXiv:1809.00425 eq. 2.8) [R]
c3 = (1 / 486 * 27 + 0.5) / (math.sqrt(2) / 2); d_k = math.acos(c3) / 3
v_ = np.sqrt([ME, MMU, MTAU]); kap = np.prod(v_) / v_.sum() ** 3
kap_s = float(np.std([np.prod(np.sqrt([ME, MMU, m])) / np.sqrt([ME, MMU, m]).sum() ** 3 for m in rng.normal(MTAU, STAU, 20000)]))
dmeas, sdm = 0.2222248, 0.0000062
say("4b Koide's kappa = 1/486 relation [R, verified, arXiv:1809.00425 eq. 2.8] on the Koide cone means cos 3 delta = %.6f, delta = %.6f vs measured %.7f +- %.7f (pull %.0f sigma); directly kappa_meas = %.8f +- %.8f vs 1/486 = %.8f (pull %.1f sigma): with pole masses the kappa relation is excluded (whether Koide intends running masses was not checked) [D/R]"
    % (c3, d_k, dmeas, sdm, (d_k - dmeas) / sdm, kap, kap_s, 1 / 486, (kap - 1 / 486) / kap_s))
# two-harmonic potential a cos 3d + b cos 6d: extremum cos 3d = -a/(4b): 2/9 needs a/b tuned
ab = -4 * math.cos(3 * 2 / 9)
say("4c a potential a cos 3 delta + b cos 6 delta has an interior extremum at cos 3 delta = -a/(4b); delta = 2/9 needs a/b = %.5f exactly: a tuned ratio [D/A]. Numerology noted, not used: 3 delta = 2/3 = Q (cos 3 delta = cos Q) [AN]" % ab)
say("4d conjecture only: delta is set by explicit breaking of the azimuthal U(1); no breaking term supplied by docs 95-105 picks 2/9 [C]")
OUT["4"] = dict(chkp=chkp, d_kappa=d_k, kappa=float(kap), kappa_s=kap_s, ab=ab)

# ---------------- 5. predictions ----------------
# leptons sit in the L-R bridge (1,3,3bar) of trinification together with the Higgs (doc 103): candidate reason why only leptons are Koide [C]
D21, D31 = 7.42e-5, 2.511e-3
def nuQ(m1): m = np.array([m1, math.sqrt(m1 ** 2 + D21), math.sqrt(m1 ** 2 + D31)]); return m.sum() / (-math.sqrt(m[0]) + math.sqrt(m[1]) + math.sqrt(m[2])) ** 2 - 2 / 3, m
m1 = brentq(lambda x: nuQ(x)[0], 1e-6, 2e-3); mn = nuQ(m1)[1]
s12, s13 = 0.307, 0.0220                               # sin^2 theta12, sin^2 theta13 (NuFIT 5.3) [I]
Ue = np.array([(1 - s12) * (1 - s13), s12 * (1 - s13), s13])
mbeta = math.sqrt(Ue @ mn ** 2)
mbb = [abs(Ue[0] * mn[0] + Ue[1] * mn[1] * np.exp(1j * a) + Ue[2] * mn[2] * np.exp(1j * b)) for a in np.linspace(0, TAU, 181) for b in np.linspace(0, TAU, 181)]
say("5  conditional predictions if the lepton bridge multiplet (charged leptons AND neutrinos, doc 103 (1,3,3bar)) obeys the same null condition [C]: normal ordering only; m1 = %.3f meV, sum = %.4f eV, m_beta = %.2f meV, m_bb in [%.2f, %.2f] meV (all Majorana phases). These follow from Koide + the -sqrt(m1) sign (doc 105), not from the structural derivation: no NEW independent prediction from doc 108; m_tau = 1776.969 MeV remains the Koide (1981) value [D/C]"
    % (m1 * 1e3, mn.sum(), mbeta * 1e3, min(mbb) * 1e3, max(mbb) * 1e3))
OUT["5"] = dict(m1=m1, sum=float(mn.sum()), mbeta=mbeta, mbb=[float(min(mbb)), float(max(mbb))])

# ---------------- 6. verdict ----------------
say("6  spin 1: NOT forced (geometry gives a finite S3 on three conical points; spin 1 is consistent up to an unobservable sign, and an SU(3) + antiunitary mirror would select SO(3) = spin 1, but no family SU(3)/SU(2) exists in docs 95-105). Quarter turn: weakened (any phi != 0, pi suffices) and accommodated by doc 102's odd-N periods under a singlet/doublet identification [AN]. Finite S3 potentials do not give Koide (fraction %.3f). delta: no forced value. NOT significant [D]" % f3)
OUT["6"] = dict(spin1_forced=False, phase_forced=False, significant=False)
json.dump(OUT, open(os.path.join(HERE, "results_struct108.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "log_struct108.txt"), "w").write("\n".join(LOG) + "\n")
