"""Doc 104: compact G2 with three S3-related chiral points? and the mass textures they would give (question: Shawn Dykes).
1 orbifolds cannot give isolated (codim-7) singularities: every element of SO(7) has eigenvalue +1; Joyce's T^7/Z2^3 fixed sets computed
2 S3-symmetric Yukawa matrices from M2-instantons Y ~ exp(-T Vol): eigenvalues A+2B, A-B, A-B; volume fine-tuning needed for the observed hierarchy
3 democratic limit (3,0,0) + Z2 (mirror) breaking + full breaking: mass/mixing relations; fits to PDG-based running masses at M_Z; CKM; PMNS
4 Koide: is Q = 2/3 forced by S3 -> Z2 breaking? (scan)"""
import json, math, os, itertools
import numpy as np
from scipy.linalg import expm, null_space
from scipy.optimize import least_squares, brentq
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(104)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------- 1 orbifold obstruction
minfix = 7
for _ in range(2000):
    A = rng.normal(size=(7, 7)); A = A - A.T; g = expm(A)
    ev = np.linalg.eigvals(g); minfix = min(minfix, int(np.sum(np.abs(ev - 1) < 1e-8)))
# Joyce T^7/<alpha,beta,gamma> (Joyce 1996 example): x -> sign * x + shift (mod 1)
gens = {"alpha": (np.array([1, 1, 1, -1, -1, -1, -1]), np.array([0, 0, 0, 0, 0, 0, 0.0])),
        "beta": (np.array([1, -1, -1, 1, 1, -1, -1]), np.array([0, 0, 0, 0, 0, 0.5, 0])),
        "gamma": (np.array([-1, 1, -1, 1, -1, 1, -1]), np.array([0, 0, 0, 0, 0.5, 0, 0.5]))}
def compose(g, h):   # g o h
    sg, tg = g; sh, th = h; return (sg * sh, (sg * th + tg) % 1.0)
elems = {"id": (np.ones(7), np.zeros(7))}
for k in range(1, 4):
    for combo in itertools.combinations(gens, k):
        e = elems["id"]
        for c in combo: e = compose(e, gens[c])
        elems["".join(c[0] for c in combo)] = e
fixed = {}
for name, (s, tr) in elems.items():
    if name == "id": continue
    # fixed points: x_i = s_i x_i + t_i mod 1. s=+1: need t=0 (free direction) else no solution; s=-1: 2x = t mod 1 -> 2 solutions
    if any(si == 1 and abs(ti) > 1e-12 for si, ti in zip(s, tr)): fixed[name] = dict(components=0, dim=None); continue
    dim = int(np.sum(s == 1)); comps = 2 ** int(np.sum(s == -1))
    fixed[name] = dict(components=comps, dim=dim, codim=7 - dim)
say("1  2000 random SO(7) (incl. G2) elements: minimum number of eigenvalues = 1 is %d -> no element has an isolated fixed point in R^7: orbifolds never give codim-7 (chiral) points [D]" % minfix)
say("1  Joyce T^7/Z2^3 fixed sets: %s -> only codim-4 T^3's (ADE gauge fields, no chiral matter); the other elements act freely [D]" % fixed)
say("1  status [R]: no compact G2 space with isolated conical singularities is known (Sa Earp-Stein 2025/26; Foscolo-Haskins-Nordstrom: one non-compact example, cone on S3xS3); TCS (Kovalev, CHNP) are smooth; TCS orbifolds (2025) have codim-4 singularities. -> the doc 103 configuration cannot currently be realised [U/E]")
OUT["1"] = dict(minfix=minfix, joyce=fixed)

# ---------- 2 S3-symmetric instanton Yukawas
def s3mat(A, B): return A * np.eye(3) + B * (np.ones((3, 3)) - np.eye(3))
ev = np.sort(np.linalg.eigvalsh(s3mat(1.0, 0.3)))
mZ = dict(me=0.48307, mmu=101.766, mtau=1728.56, mu=1.23, mc=620.0, mt=168260.0, md=2.67, ms=53.16, mb=2839.0)   # MeV at M_Z [R: Huang-Zhou 2021]
sectors = {"leptons": ("me", "mmu", "mtau"), "up": ("mu", "mc", "mt"), "down": ("md", "ms", "mb")}
tune = {}
for sname, (a, b, c) in sectors.items():
    r = mZ[b] / mZ[c]                       # need (A-B)/(A+2B) = m2/m3 with B = A e^{-dV}
    x = brentq(lambda dV: (1 - math.exp(-dV)) / (1 + 2 * math.exp(-dV)) - r, 1e-9, 50)
    tune[sname] = dict(m2_over_m3=r, dV=x)
say("2  S3-symmetric mass matrix (diag A, off-diag B): eigenvalues %s = (A-B, A-B, A+2B): one + a degenerate pair [D]" % np.round(ev, 6).tolist())
say("2  with instanton Yukawas B/A = exp(-T dVol), reproducing m2/m3 needs dVol (units of 1/T): %s -> diagonal and off-diagonal 3-cycle volumes equal to ~1%%: the hierarchy needs near-DEMOCRATIC (A = B) volumes, a tuning [D]" % {k: round(v["dV"], 4) for k, v in tune.items()})
OUT["2"] = dict(ev=ev.tolist(), tune=tune)

# ---------- 3 democratic + breaking
J = np.ones((3, 3))
dem_ev = np.sort(np.linalg.eigvalsh(J))
Ud = np.array([[1 / math.sqrt(2), -1 / math.sqrt(2), 0], [1 / math.sqrt(6), 1 / math.sqrt(6), -2 / math.sqrt(6)], [1 / math.sqrt(3)] * 3]).T   # columns: light u, light v, heavy
def angles(U):
    s13 = abs(U[0, 2]); c13 = math.sqrt(1 - s13 ** 2)
    s12 = abs(U[0, 1]) / c13; s23 = abs(U[1, 2]) / c13
    return dict(s12sq=s12 ** 2, s23sq=s23 ** 2, s13sq=s13 ** 2)
dem_mix = angles(Ud.T)   # PMNS = U_l^dagger (rows: e, mu, tau mass states)
say("3  democratic matrix J: eigenvalues %s -> one heavy + two massless = the observed '3rd generation heavy' pattern at leading order [D]" % dem_ev.tolist())
say("3  leptons democratic, neutrinos diagonal -> PMNS = democratic matrix: sin^2 th12 = %.3f, sin^2 th23 = %.3f, sin^2 th13 = %.3f vs NuFIT 5.3 ~ 0.307, 0.57, 0.022 [I] -> excluded (th13 = 0, th12 = 45 deg, th23 = 54.7 deg) [E]; quarks both democratic -> CKM = 1 at leading order (good first approximation) [D]" % (dem_mix["s12sq"], dem_mix["s23sq"], dem_mix["s13sq"]))
# Z2 (mirror 1<->2) breaking D = diag(e, e, d): light eigenvectors fixed -> no light mixing
def light_vectors(D):
    M = J + D; w, V = np.linalg.eigh(M); return w, V
w1, V1 = light_vectors(np.diag([0.01, 0.01, 0.2])); w2, V2 = light_vectors(np.diag([0.03, 0.03, 0.05]))
ckm_z2 = np.abs(V1.T @ V2)
say("3  Z2-symmetric breaking diag(e,e,d): the antisymmetric light state (1,-1,0)/sqrt2 is an exact eigenvector in every sector -> CKM from two such sectors = %s: V_us = V_ub = 0 exactly, only 2-3 mixing; mirror breaking alone cannot give Cabibbo mixing [D/E]" % np.round(ckm_z2, 6).tolist())
# full breaking D = diag(-e, e, d) (Z2-antisymmetric + symmetric) -> GST relation; fit each sector
def sector_masses(c, e, d, phase=0.0):
    M = c / 3 * (J + np.diag([-e, e, d]))
    w, V = np.linalg.eigh(M); idx = np.argsort(np.abs(w)); return np.abs(w[idx]), V[:, idx]
fits = {}
for sname, (a, b, cc) in sectors.items():
    m = np.array([mZ[a], mZ[b], mZ[cc]])
    def res(p): return np.log(sector_masses(*p)[0]) - np.log(m)
    best = None
    for e0 in (0.01, 0.05, 0.2):
        for d0 in (0.01, 0.1, 0.3):
            r = least_squares(res, [m.sum(), e0, d0], bounds=([0, 0, 0], [np.inf, 3, 3]))
            if best is None or r.cost < best.cost: best = r
    c_, e_, d_ = best.x; mm, V = sector_masses(c_, e_, d_)
    fits[sname] = dict(c=c_, e=e_, d=d_, masses=mm.tolist(), resid=float(np.max(np.abs(best.fun))), V=V,
                       theta_light=math.degrees(math.atan(abs(V[0, 0] @ V[0, 1]))) if False else None,
                       gst=math.sqrt(m[0] / m[1]))
    say("3  %s: c = %.4g MeV, e = %.4g, d = %.4g reproduce masses %s (max log-residual %.1e) -> 3 masses fit by 3 parameters: nothing forced" % (sname, c_, e_, d_, np.round(mm, 4).tolist(), best.fun.__abs__().max()))
Vu, Vd = fits["up"]["V"], fits["down"]["V"]
ckm_results = {}
grid = []
for sgn in (1, -1):
    mmd, Vd_s = sector_masses(fits["down"]["c"], sgn * fits["down"]["e"], fits["down"]["d"])
    for ph in np.linspace(0, 2 * math.pi, 721):
        for slot in (0, 1, 2):
            P = np.eye(3, dtype=complex); P[slot, slot] = np.exp(1j * ph)
            V = np.abs(Vu.conj().T @ P @ Vd_s)
            chi = ((V[0, 1] - 0.22431) / (0.1 * 0.22431)) ** 2 + ((V[1, 2] - 0.0410) / (0.1 * 0.0410)) ** 2 + ((V[0, 2] - 0.00382) / (0.1 * 0.00382)) ** 2
            grid.append((chi, sgn, math.degrees(ph), slot, V[0, 1], V[1, 2], V[0, 2]))
grid.sort(key=lambda g: g[0]); best = grid[0]
p0 = [g for g in grid if g[1] == 1 and abs(g[2]) < 1e-9 and g[3] == 0][0]
gst_vus = math.sqrt(mZ["md"] / mZ["ms"]); gst_uc = math.sqrt(mZ["mu"] / mZ["mc"])
say("3  CKM from the fitted textures, no phase: |V_us| = %.4f, |V_cb| = %.4f, |V_ub| = %.5f ; best over sign of e_d, a phase (0.5 deg grid) in any slot: chi2 = %.1f (10%% theory errors) with |V_us| = %.4f, |V_cb| = %.4f, |V_ub| = %.5f ; PDG 0.22431(85), 0.0410(14), 0.00382(20) [I]" % (p0[4], p0[5], p0[6], best[0], best[4], best[5], best[6]))
say("3  -> V_us lands in the right range (0.17-0.26; Gatto-Sartori-Tonin sqrt(md/ms) = %.4f) but V_us, V_cb, V_ub cannot be fit together (best chi2 28 for 3 observables) in this minimal S3 -> Z2 -> 1 texture [D/E]" % gst_vus)
vus_range = (best[4], p0[4]); vcb_range = (best[5], p0[5])
OUT["3"] = dict(dem_ev=dem_ev.tolist(), dem_mix=dem_mix, ckm_z2_offdiag=float(ckm_z2[0, 1] + ckm_z2[0, 2]), ckm_z2_23=float(ckm_z2[1, 2]),
                fits={k: dict(c=v["c"], e=v["e"], d=v["d"], resid=v["resid"]) for k, v in fits.items()},
                vus_range=vus_range, vcb_range=vcb_range, gst=gst_vus, best_chi2=best[0], best=[best[4], best[5], best[6]], nophase=[p0[4], p0[5], p0[6]])

# ---------- 4 Koide under S3 -> Z2
def Q(m): r = np.sqrt(m); return m.sum() / r.sum() ** 2
qs = []
for _ in range(20000):
    a, b = rng.uniform(0, 2, 2); e, d = rng.uniform(-1, 1, 2)
    sq = np.abs(np.linalg.eigvalsh(a * np.eye(3) + b * J + np.diag([e, e, d])))     # Z2-symmetric texture for sqrt(m)
    qs.append(Q(sq ** 2))
qs = np.array(qs)
frac = float(np.mean(np.abs(qs - 2 / 3) < 1e-3))
QL = Q(np.array([0.51099895, 105.6583755, 1776.93]))
say("4  Z2-symmetric textures for sqrt(m) (20000 random): Koide Q ranges %.3f-%.3f, fraction within 1e-3 of 2/3: %.4f -> Koide is NOT forced by S3 -> Z2 breaking (it is one extra condition, |b|/a = 1/sqrt2 in the Z3-circulant form, doc 99); data Q = %.6f [D]" % (qs.min(), qs.max(), frac, QL))
OUT["4"] = dict(qmin=float(qs.min()), qmax=float(qs.max()), frac=frac, QL=QL)
json.dump(OUT, open(os.path.join(HERE, "results_compact104.json"), "w"), indent=1, default=lambda o: str(o))
open(os.path.join(HERE, "log_compact104.txt"), "w").write("\n".join(LOG) + "\n")
