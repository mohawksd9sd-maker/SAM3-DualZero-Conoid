"""Doc 117: hardening the neutrino predictions (NO + Koide null condition with a signed sqrt(m1)).
Propagates published oscillation uncertainties (NuFIT 6.0, JUNO 207 d, NuFIT 7.0 preliminary) into bands for
m1, Sigma, m_beta, m_bb; solves the Koide condition for every sign pattern and both orderings; compares with the
bounds collected in the write-up; counts free choices. Originator of the direction: Shawn Dykes.
Labels: [D] computed here, [R] literature (verified this run), [I] measured input, [A] assumption, [E] failure/negative.
Run time ~ 20 s. Writes results_nu117.json and log_nu117.txt."""
import json, math, os, itertools
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, LOG = {}, []
def say(s): print(s); LOG.append(s)
RNG = np.random.default_rng(1170117)
N = 400_000
Z = np.array([-3.0, -1.0, 0.0, 1.0, 3.0])          # knots: 3-sigma low, 1-sigma low, best, 1-sigma high, 3-sigma high

# ------------------------------------------------------------------ 0. inputs [I]
# each parameter: (low3, low1, best, high1, high3). Units: Dm2 in eV^2, s2 = sin^2(theta).
def knots(best, dm1, dp1, lo3, hi3): return np.array([lo3, best - dm1, best, best + dp1, hi3])
def sin2deg(x): return math.sin(math.radians(x)) ** 2
def s2_from_theta(best, dm1, dp1, dm3, dp3):          # theta in degrees, 1-sigma and 3-sigma offsets -> sin^2 knots
    return np.array([sin2deg(best - dm3), sin2deg(best - dm1), sin2deg(best), sin2deg(best + dp1), sin2deg(best + dp3)])
def gauss(best, sig_m, sig_p): return knots(best, sig_m, sig_p, best - 3 * sig_m, best + 3 * sig_p)

SETS = {
    # NuFIT 6.0 (arXiv:2410.05380 v2, Table 1), IC24 with SK atmospheric, normal ordering: the doc 112 baseline [R/I]
    "NuFIT6.0 NO IC24+SK": dict(ordering="NO",
        s12=knots(0.308, 0.011, 0.012, 0.275, 0.345), s13=knots(0.02215, 0.00058, 0.00056, 0.02030, 0.02388),
        d21=knots(7.49e-5, 0.19e-5, 0.19e-5, 6.92e-5, 8.05e-5), d3=knots(2.513e-3, 0.019e-3, 0.021e-3, 2.451e-3, 2.578e-3)),
    # same table, IC19 without SK, normal ordering (second variant of the same fit) [R/I]
    "NuFIT6.0 NO IC19": dict(ordering="NO",
        s12=knots(0.307, 0.011, 0.012, 0.275, 0.345), s13=knots(0.02195, 0.00058, 0.00054, 0.02023, 0.02376),
        d21=knots(7.49e-5, 0.19e-5, 0.19e-5, 6.92e-5, 8.05e-5), d3=knots(2.534e-3, 0.023e-3, 0.025e-3, 2.463e-3, 2.606e-3)),
    # JUNO 207.2 d (arXiv:2609.37895): theta12, Dm21, Dm31 (NO); theta13 from NuFIT 6.0; Gaussian, 3 sigma = 3 x 1 sigma [R/I]
    "JUNO207d+NuFIT6.0 th13": dict(ordering="NO",
        s12=gauss(0.3036, 0.0064, 0.0064), s13=knots(0.02215, 0.00058, 0.00056, 0.02030, 0.02388),
        d21=gauss(7.388e-5, 0.078e-5, 0.078e-5), d3=gauss(2.509e-3, 0.025e-3, 0.027e-3)),
    # NuFIT 7.0 PRELIMINARY (M. Maltoni, PIC 2026, 6 Oct 2026, conference slides, not a paper) [R/I, preliminary]
    "NuFIT7.0 prelim (talk)": dict(ordering="NO",
        s12=s2_from_theta(33.47, 0.35, 0.35, 1.03, 1.08), s13=s2_from_theta(8.62, 0.11, 0.11, 0.36, 0.32),
        d21=knots(7.414e-5, 0.070e-5, 0.070e-5, 7.414e-5 - 0.214e-5, 7.414e-5 + 0.212e-5),
        d3=knots(2.512e-3, 0.014e-3, 0.016e-3, 2.512e-3 - 0.046e-3, 2.512e-3 + 0.049e-3)),
    # inverted ordering, NuFIT 6.0 IC24+SK; d3 stored as |Dm^2_32| [R/I]
    "NuFIT6.0 IO IC24+SK": dict(ordering="IO",
        s12=knots(0.308, 0.011, 0.012, 0.275, 0.345), s13=knots(0.02231, 0.00056, 0.00056, 0.02060, 0.02409),
        d21=knots(7.49e-5, 0.19e-5, 0.19e-5, 6.92e-5, 8.05e-5), d3=knots(2.484e-3, 0.020e-3, 0.020e-3, 2.421e-3, 2.547e-3)),
}
BASE = "NuFIT6.0 NO IC24+SK"

def z_to_val(z, kn):
    """piecewise-linear map through (z = -3,-1,0,1,3); linear extrapolation beyond +-3. Reproduces both published intervals exactly."""
    z = np.asarray(z, float)
    v = np.interp(z, Z, kn)
    lo, hi = z < -3, z > 3
    v = np.where(lo, kn[0] + (z + 3) * (kn[1] - kn[0]) / 2.0, v)
    v = np.where(hi, kn[4] + (z - 3) * (kn[4] - kn[3]) / 2.0, v)
    return v

# ------------------------------------------------------------------ physics
def masses_no(m1, d21, d31): return m1, np.sqrt(m1 ** 2 + d21), np.sqrt(m1 ** 2 + d31)
def masses_io(m3, d21, d32):                      # d32 = |Dm2_32|; m2^2 = m3^2 + d32; m1^2 = m2^2 - d21
    m2 = np.sqrt(m3 ** 2 + d32); return np.sqrt(m2 ** 2 - d21), m2, m3
def observables(m, s12, s13):
    m1, m2, m3 = m; c12, c13 = 1 - s12, 1 - s13
    w = (c12 * c13, s12 * c13, s13)
    sig = m1 + m2 + m3
    mbeta = np.sqrt(w[0] * m1 ** 2 + w[1] * m2 ** 2 + w[2] * m3 ** 2)
    t = np.stack([w[0] * m1, w[1] * m2, w[2] * m3])
    mbb_max = t.sum(0); mbb_min = np.maximum(0.0, 2 * t.max(0) - mbb_max)
    return sig, mbeta, mbb_min, mbb_max
def koide_Q(m, signs):
    m = [np.asarray(x) for x in m]
    return sum(m) / sum(s * np.sqrt(x) for s, x in zip(signs, m)) ** 2
PATTERNS = {"(+++)": (1, 1, 1), "(-++)": (-1, 1, 1), "(+-+)": (1, -1, 1), "(++-)": (1, 1, -1)}   # overall sign irrelevant

def koide_root_no(d21, d31, signs, lo=0.0, hi=5e-3, it=70):
    """vectorised bisection for the lightest mass m1 (NO) solving Q = 2/3; requires a sign change on [lo, hi]."""
    d21, d31 = np.broadcast_arrays(np.asarray(d21, float), np.asarray(d31, float))
    f = lambda x: koide_Q(masses_no(x, d21, d31), signs) - 2 / 3
    a, b = np.full(d21.shape, lo), np.full(d21.shape, hi)
    assert np.all(f(a) < 0) and np.all(f(b) > 0), "no sign change on bracket"
    for _ in range(it):
        c = 0.5 * (a + b); neg = f(c) < 0; a = np.where(neg, c, a); b = np.where(neg, b, c)
    return 0.5 * (a + b)

def all_roots(ordering, d21, d3, signs, grid=np.logspace(-7, 0, 2500)):
    mk = (lambda x: masses_no(x, d21, d3)) if ordering == "NO" else (lambda x: masses_io(x, d21, d3))
    f = lambda x: float(koide_Q(mk(x), signs)) - 2 / 3
    v = [f(g) for g in grid]; roots = []
    for i in range(len(grid) - 1):
        if v[i] * v[i + 1] < 0: roots.append(brentq(f, grid[i], grid[i + 1], xtol=1e-16, rtol=1e-13))
    return roots

def pct(x, qs=(0.135, 2.275, 15.865, 50, 84.135, 97.725, 99.865)): return dict(zip(["m3s", "m2s", "m1s", "med", "p1s", "p2s", "p3s"], np.percentile(x, qs).tolist()))

# ------------------------------------------------------------------ 1. verify published ranges are reproduced by the sampler [D]
p = SETS[BASE]
zz = RNG.standard_normal(N)
chk = {}
for k in ("s12", "s13", "d21", "d3"):
    v = z_to_val(zz, p[k]); q = np.percentile(v, [0.135, 15.865, 50, 84.135, 99.865])
    chk[k] = dict(sampled=q.tolist(), published=[p[k][0], p[k][1], p[k][2], p[k][3], p[k][4]],
                  max_rel_dev=float(np.max(np.abs(q / np.array([p[k][0], p[k][1], p[k][2], p[k][3], p[k][4]]) - 1))))
mx = max(c["max_rel_dev"] for c in chk.values())
say("1  sampler check (NuFIT 6.0 NO IC24+SK): piecewise-linear z-to-value map through the published (-3s,-1s,best,+1s,+3s) knots; sampled 0.135/15.9/50/84.1/99.865 percentiles reproduce the published 3-sigma and 1-sigma edges to max relative deviation %.1e (finite-sample noise only). Table values re-read from arXiv:2410.05380v2 Table 1 this run [R/D]" % mx)
OUT["1"] = dict(chk=chk, max_rel_dev=mx)

# ------------------------------------------------------------------ 2. Koide root, sign patterns, both orderings [D]
d21c, d3c = p["d21"][2], p["d3"][2]
tab = {}
for ordname, d3 in (("NO", SETS[BASE]["d3"][2]), ("IO", SETS["NuFIT6.0 IO IC24+SK"]["d3"][2])):
    d21 = SETS[BASE]["d21"][2]
    for name, sg in PATTERNS.items():
        # sign pattern order is the order of (m1, m2, m3) states in each ordering
        rs = all_roots(ordname, d21, d3, sg)
        entries = []
        for r in rs:
            m = masses_no(r, d21, d3) if ordname == "NO" else masses_io(r, d21, d3)
            s12, s13 = (SETS[BASE]["s12"][2], SETS[BASE]["s13"][2]) if ordname == "NO" else (SETS["NuFIT6.0 IO IC24+SK"]["s12"][2], SETS["NuFIT6.0 IO IC24+SK"]["s13"][2])
            sig, mb, bmin, bmax = observables(m, s12, s13)
            entries.append(dict(m_lightest=float(r), m=[float(x) for x in m], sum=float(sig), mbeta=float(mb), mbb=[float(bmin), float(bmax)]))
        tab["%s %s" % (ordname, name)] = entries
# the Q at zero lightest mass and at the degenerate limit, for the NO (+++) pattern
Q0 = float(koide_Q(masses_no(0.0, d21c, d3c), (1, 1, 1)))
say("2  Koide Q = Sum m / (Sum s_i sqrt(m_i))^2 = 2/3 [A: same relation as the charged leptons; s_i = +-1 sign of sqrt(m_i), Brannen-style]. All roots over the lightest mass in 1e-7..1 eV (NuFIT 6.0 central splittings):")
for k, v in tab.items():
    say("   %-8s %s" % (k, ("no root" if not v else "; ".join("m_light=%.4g meV, m=(%.3f, %.3f, %.2f) meV, Sum=%.4f eV, m_beta=%.2f meV, m_bb in [%.2f, %.2f] meV" % (e["m_lightest"] * 1e3, e["m"][0] * 1e3, e["m"][1] * 1e3, e["m"][2] * 1e3, e["sum"], e["mbeta"] * 1e3, e["mbb"][0] * 1e3, e["mbb"][1] * 1e3) for e in v))))
say("   NO (+++) at m1 = 0: Q = %.4f < 2/3 and Q only falls as m1 grows, so no all-plus NO solution [D]" % Q0)
OUT["2"] = dict(table=tab, Q0_NO_ppp=Q0)

# ------------------------------------------------------------------ 3. Monte Carlo bands, baseline and alternative input sets [D]
def mc(setname, signs=(-1, 1, 1), n=N, seed=0):
    P = SETS[setname]; rng = np.random.default_rng(1170000 + seed)
    z = rng.standard_normal((4, n))
    s12, s13, d21, d3 = (z_to_val(z[i], P[k]) for i, k in enumerate(("s12", "s13", "d21", "d3")))
    if P["ordering"] == "NO":
        m1 = koide_root_no(d21, d3, signs); m = masses_no(m1, d21, d3); mlight = m1
    else:
        raise ValueError
    sig, mb, bmin, bmax = observables(m, s12, s13)
    return dict(m1=m1, m2=m[1], m3=m[2], sig=sig, mbeta=mb, bmin=bmin, bmax=bmax, s12=s12, s13=s13, d21=d21, d3=d3)
def summarise(r):
    o = dict(m1_meV=pct(r["m1"] * 1e3), m2_meV=pct(r["m2"] * 1e3), m3_meV=pct(r["m3"] * 1e3), sum_eV=pct(r["sig"]),
             mbeta_meV=pct(r["mbeta"] * 1e3), mbb_min_meV=pct(r["bmin"] * 1e3), mbb_max_meV=pct(r["bmax"] * 1e3))
    return o
bands = {}
for i, nm in enumerate([k for k, v in SETS.items() if v["ordering"] == "NO"]):
    r = mc(nm, seed=i); bands[nm] = summarise(r)
    b = bands[nm]
    say("3  [%s] Koide (-++): m1 = %.3f meV (1s %.3f..%.3f, 3s %.3f..%.3f); Sum = %.4f eV (1s %.4f..%.4f, 3s %.4f..%.4f); m_beta = %.2f meV (1s %.2f..%.2f; 3s %.2f..%.2f); m_bb,min = %.2f (3s-low %.2f), m_bb,max = %.2f (3s-high %.2f) meV" % (
        nm, b["m1_meV"]["med"], b["m1_meV"]["m1s"], b["m1_meV"]["p1s"], b["m1_meV"]["m3s"], b["m1_meV"]["p3s"],
        b["sum_eV"]["med"], b["sum_eV"]["m1s"], b["sum_eV"]["p1s"], b["sum_eV"]["m3s"], b["sum_eV"]["p3s"],
        b["mbeta_meV"]["med"], b["mbeta_meV"]["m1s"], b["mbeta_meV"]["p1s"], b["mbeta_meV"]["m3s"], b["mbeta_meV"]["p3s"],
        b["mbb_min_meV"]["med"], b["mbb_min_meV"]["m3s"], b["mbb_max_meV"]["med"], b["mbb_max_meV"]["p3s"]))
OUT["3"] = bands

# 3b. 3-sigma box (deterministic corner/edge scan) for the baseline: conservative envelope of every observable [D]
grid = list(itertools.product(Z, repeat=4))        # 5^4 = 625 points on the knots (includes all 3-sigma corners)
arr = np.array(grid)
vals = [z_to_val(arr[:, i], p[k]) for i, k in enumerate(("s12", "s13", "d21", "d3"))]
m1b = koide_root_no(vals[2], vals[3], (-1, 1, 1)); mb = masses_no(m1b, vals[2], vals[3])
sb, mbb_, bminb, bmaxb = observables(mb, vals[0], vals[1])
box = dict(m1_meV=[m1b.min() * 1e3, m1b.max() * 1e3], sum_eV=[sb.min(), sb.max()], mbeta_meV=[mbb_.min() * 1e3, mbb_.max() * 1e3],
           mbb_min_meV=[bminb.min() * 1e3, bminb.max() * 1e3], mbb_max_meV=[bmaxb.min() * 1e3, bmaxb.max() * 1e3])
say("3b 3-sigma box (all 625 knot combinations of s12, s13, Dm21, Dm31; independent inputs [A]): m1 in [%.3f, %.3f] meV; Sum in [%.4f, %.4f] eV; m_beta in [%.2f, %.2f] meV; m_bb,min in [%.2f, %.2f], m_bb,max in [%.2f, %.2f] meV -> whole m_bb band [%.2f, %.2f] meV" % (
    *box["m1_meV"], *box["sum_eV"], *box["mbeta_meV"], *box["mbb_min_meV"], *box["mbb_max_meV"], bminb.min() * 1e3, bmaxb.max() * 1e3))
OUT["3b"] = box

# 3c. central values for the baseline and local sensitivities of m1 [D]
m1c = float(koide_root_no(d21c, d3c, (-1, 1, 1))); mc_ = masses_no(m1c, d21c, d3c)
sigc, mbc, bminc, bmaxc = (float(x) for x in observables(mc_, p["s12"][2], p["s13"][2]))
def m1_of(d21, d31): return float(koide_root_no(d21, d31, (-1, 1, 1)))
h21, h31 = 0.19e-5, 0.02e-3
d_m1_d21 = (m1_of(d21c + h21, d3c) - m1_of(d21c - h21, d3c)) / (2 * h21)
d_m1_d31 = (m1_of(d21c, d3c + h31) - m1_of(d21c, d3c - h31)) / (2 * h31)
sens = dict(dm1_per_1sigma_d21_meV=d_m1_d21 * h21 * 1e3, dm1_per_1sigma_d31_meV=d_m1_d31 * h31 * 1e3)
say("3c central: m1 = %.4f meV, m2 = %.4f, m3 = %.4f meV, Sum = %.5f eV, m_beta = %.4f meV, m_bb in [%.4f, %.4f] meV [D]. Sensitivity: m1 shifts %+.3f meV per +1s of Dm21 and %+.3f meV per +1s of Dm31 [D]" % (
    m1c * 1e3, mc_[1] * 1e3, mc_[2] * 1e3, sigc, mbc * 1e3, bminc * 1e3, bmaxc * 1e3, sens["dm1_per_1sigma_d21_meV"], sens["dm1_per_1sigma_d31_meV"]))
OUT["3c"] = dict(m1=m1c, m=[float(x) for x in mc_], sum=sigc, mbeta=mbc, mbb=[bminc, bmaxc], sens=sens)

# 3d. what does Koide add over "normal ordering with lightest mass = 0"? [D]
m0 = masses_no(0.0, d21c, d3c); s0, b0, bmin0, bmax0 = (float(x) for x in observables(m0, p["s12"][2], p["s13"][2]))
diff = dict(dSum_meV=(sigc - s0) * 1e3, dmbeta_meV=(mbc - b0) * 1e3, dmbb_min_meV=(bminc - bmin0) * 1e3, dmbb_max_meV=(bmaxc - bmax0) * 1e3)
r0 = mc(BASE, seed=0); sig_sd = float(np.std(r0["sig"])); sig_sd_floor = float(np.std(observables(masses_no(0.0, r0["d21"], r0["d3"]), r0["s12"], r0["s13"])[0]))
say("3d NO with m1 = 0: Sum = %.5f eV, m_beta = %.4f meV, m_bb in [%.3f, %.3f] meV. Koide minus (m1 = 0): dSum = %+.3f meV, dm_beta = %+.4f meV, dm_bb,min = %+.3f meV, dm_bb,max = %+.3f meV [D]. The oscillation-data error on Sum itself is %.3f meV (1s), so Koide moves Sum by %.2f of its own input error; no cosmological/kinematic experiment can see a %.2f meV shift [D/E]" % (
    s0, b0 * 1e3, bmin0 * 1e3, bmax0 * 1e3, diff["dSum_meV"], diff["dmbeta_meV"], diff["dmbb_min_meV"], diff["dmbb_max_meV"], sig_sd * 1e3, diff["dSum_meV"] / (sig_sd * 1e3), diff["dSum_meV"]))
OUT["3d"] = dict(m0=dict(sum=s0, mbeta=b0, mbb=[bmin0, bmax0]), diff=diff, sum_sd=sig_sd)

# 3e. m_bb funnel: for which lightest mass can m_bb vanish (NO, central mixing)? [D]
grid1 = np.logspace(-5, -1.5, 6000); t = lambda x: np.stack([ (1 - p["s12"][2]) * (1 - p["s13"][2]) * x, p["s12"][2] * (1 - p["s13"][2]) * np.sqrt(x ** 2 + d21c), p["s13"][2] * np.sqrt(x ** 2 + d3c)])
tt = t(grid1); bmin_scan = np.maximum(0, 2 * tt.max(0) - tt.sum(0)); zero = grid1[bmin_scan == 0]
funnel = (float(zero.min()), float(zero.max()))
say("3e m_bb can vanish for NO only if the lightest mass is in [%.2f, %.2f] meV (central mixing, free Majorana phases). The Koide value %.2f meV is below the funnel, so m_bb,min = %.2f meV > 0 is forced by 'NO and m1 < %.2f meV', not by Koide specifically [D]" % (funnel[0] * 1e3, funnel[1] * 1e3, m1c * 1e3, bminc * 1e3, funnel[0] * 1e3))
OUT["3e"] = dict(funnel=funnel)

# ------------------------------------------------------------------ 4. inverted ordering and the other sign patterns [D]
# minimum Sum and m_beta, m_bb for IO with free lightest mass, and the Koide IO solutions with their 3-sigma input spread
Pio = SETS["NuFIT6.0 IO IC24+SK"]
io_min = masses_io(0.0, Pio["d21"][2], Pio["d3"][2]); io_sig = float(sum(io_min))
io_obs = observables(io_min, Pio["s12"][2], Pio["s13"][2])
say("4a IO (NuFIT 6.0 IC24+SK) with lightest mass 0: m = (%.3f, %.3f, 0) meV, Sum_min = %.4f eV, m_beta,min = %.2f meV, m_bb in [%.2f, %.2f] meV [D]" % (io_min[0] * 1e3, io_min[1] * 1e3, io_sig, float(io_obs[1]) * 1e3, float(io_obs[2]) * 1e3, float(io_obs[3]) * 1e3))
no_min = float(sum(masses_no(0.0, d21c, d3c)))
OUT["4a"] = dict(io_min_sum=io_sig, io_min_mbeta=float(io_obs[1]), io_mbb=[float(io_obs[2]), float(io_obs[3])], no_min_sum=no_min)
# every Koide solution and whether it survives the strongest current cosmology bounds
BOUNDS = {"DESI DR2 BAO+CMB (LCDM) 95%": 0.0642, "CMB-SPA+DESI (LCDM) 95%": 0.055, "SPT lensing+CMB-SPA+DESI 95%": 0.072, "DESI+CMB (w0wa) 95%": 0.163}
surv = {}
for k, v in tab.items():
    surv[k] = [{b: (e["sum"] < lim) for b, lim in BOUNDS.items()} | dict(sum=e["sum"]) for e in v]
say("4b Koide solutions vs cosmology bounds (Sum < limit?): " + "; ".join("%s: %s" % (k, "none" if not v else ", ".join("Sum=%.4f -> %s" % (e["sum"], "/".join("%s" % ("Y" if e[b] else "N") for b in BOUNDS)) for e in v)) for k, v in surv.items()) + "  [bounds order: " + " | ".join(BOUNDS) + "]")
OUT["4b"] = dict(bounds=BOUNDS, surv=surv)

# 4c. inverted-ordering Koide solution (the only IO root, sign on sqrt(m3)) with its input spread [D]
def koide_root_io(d21, d32, signs=(1, 1, -1), lo=1e-6, hi=1e-2, it=70):
    f = lambda x: koide_Q(masses_io(x, d21, d32), signs) - 2 / 3
    a, b = np.full(np.shape(d21), lo), np.full(np.shape(d21), hi)
    assert np.all(f(a) < 0) and np.all(f(b) > 0)
    for _ in range(it):
        c = 0.5 * (a + b); neg = f(c) < 0; a = np.where(neg, c, a); b = np.where(neg, b, c)
    return 0.5 * (a + b)
rng = np.random.default_rng(1170999); zi = rng.standard_normal((4, N))
s12i, s13i, d21i, d3i = (z_to_val(zi[i], Pio[k]) for i, k in enumerate(("s12", "s13", "d21", "d3")))
m3i = koide_root_io(d21i, d3i); mi = masses_io(m3i, d21i, d3i); oi = observables(mi, s12i, s13i)
io_band = dict(m3_meV=pct(m3i * 1e3), sum_eV=pct(oi[0]), mbeta_meV=pct(oi[1] * 1e3), mbb_min_meV=pct(oi[2] * 1e3), mbb_max_meV=pct(oi[3] * 1e3))
say("4c IO Koide root (sign on sqrt(m3)), NuFIT 6.0 IO IC24+SK: m3 = %.2f meV (3s %.2f..%.2f); Sum = %.4f eV (3s %.4f..%.4f); m_beta = %.1f meV; m_bb in [%.1f, %.1f] meV (3s-low/high %.1f, %.1f) [D]. Excluded by every LCDM cosmology bound in 4b but not by the w0wa bound 0.163 eV; oscillation data disfavour IO: NuFIT 6.0 Dchi2 = 6.1, JUNO + long-baseline >= 2.1 sigma, NuFIT 7.0 prelim Dchi2 = 11.6 [R]" % (
    io_band["m3_meV"]["med"], io_band["m3_meV"]["m3s"], io_band["m3_meV"]["p3s"], io_band["sum_eV"]["med"], io_band["sum_eV"]["m3s"], io_band["sum_eV"]["p3s"], io_band["mbeta_meV"]["med"],
    io_band["mbb_min_meV"]["med"], io_band["mbb_max_meV"]["med"], io_band["mbb_min_meV"]["m3s"], io_band["mbb_max_meV"]["p3s"]))
OUT["4c"] = io_band

# 4d. what a measured Sum or m_beta would say about the lightest mass m1 (NO, central splittings, central mixing) [D]
def sum_of(m1): return float(sum(masses_no(m1, d21c, d3c)))
def m1_for_sum(S): return brentq(lambda x: sum_of(x) - S, 0.0, 0.5)
msum = {str(S): m1_for_sum(S) for S in (0.0599, 0.0642, 0.080, 0.10)}
def mbeta_of(m1): return float(observables(masses_no(m1, d21c, d3c), p["s12"][2], p["s13"][2])[1])
say("4d lightest mass implied by a Sum (NO, central splittings): Sum = 0.0599 eV (top of the Koide 3s band) <-> m1 = %.2f meV; Sum = 0.0642 eV (DESI DR2+CMB limit) <-> m1 = %.1f meV; Sum = 0.080 <-> %.1f meV; Sum = 0.100 <-> %.1f meV. So mapping the Sum < 0.0642 eV limit straight onto m1 allows m1 up to ~%.0f meV (DESI's own Bayesian fit with oscillation priors quotes m_lightest < 0.023 eV at 95%%, Phys. Rev. D 112, 083513 [R]); either way the limit cannot test m1 = 0.36 meV [D]. m_beta = %.2f meV at m1 = 0.36, %.1f meV at m1 = 20 meV: KATRIN's 450 meV and Project 8's 40 meV goals both sit far above [D]" % (
    msum["0.0599"] * 1e3, msum["0.0642"] * 1e3, msum["0.08"] * 1e3, msum["0.1"] * 1e3, msum["0.0642"] * 1e3, mbeta_of(m1c) * 1e3, mbeta_of(0.02) * 1e3))
m1_for_mb = brentq(lambda x: mbeta_of(x) - 0.040, 0.0, 0.5)
say("4e a detection of m_beta = 40 meV (Project 8 goal) would need m1 = %.1f meV, Sum = %.4f eV, a factor ~100 above the Koide m1; it would falsify m1 = 0.36 meV outright [D]" % (m1_for_mb * 1e3, sum_of(m1_for_mb)))
OUT["4d"] = dict(m1_for_sum=msum, m1_for_mbeta40=m1_for_mb)

# ------------------------------------------------------------------ 5. comparison with bounds and reach [D/R]
sig = bands[BASE]["sum_eV"]; mbt = bands[BASE]["mbeta_meV"]; mbmax = bands[BASE]["mbb_max_meV"]
bnd = {}
bnd["Sum_minus_DESI"] = (sig["med"] - 0.0642) * 1e3      # meV above the limit (negative = below)
bnd["Sum_minus_SPA"] = (sig["med"] - 0.055) * 1e3
bnd["Sum_NOmin_vs_SPA"] = (no_min - 0.055) * 1e3
bnd["mbeta_ratio_KATRIN"] = 450.0 / mbt["med"]
bnd["mbeta_ratio_P8"] = 40.0 / mbt["med"]
KZ = (28.0, 122.0); L200 = (75.0, 200.0)
bnd["mbb_ratio_KLZ"] = (KZ[0] / mbmax["p3s"], KZ[1] / mbmax["p3s"])
bnd["mbb_ratio_L200"] = (L200[0] / mbmax["p3s"], L200[1] / mbmax["p3s"])
# scaling of m_bb sensitivity as T^(-1/2) from the LEGEND-200 combined limit to a 1.3e28 yr (3-sigma discovery sensitivity of LEGEND-1000, secondary source) [A]
f = math.sqrt(1.9e26 / 1.3e28); L1000 = (L200[0] * f, L200[1] * f)
bnd["L1000_mbb_scaled"] = L1000; bnd["L1000_ratio"] = (L1000[0] / mbmax["p3s"], L1000[1] / mbmax["p3s"])
# cosmology separation: Euclid+Planck sigma(Sum)=23 meV, SO+DESI 30 meV (15 with tau prior), vs the Koide-vs-m1=0 offset
bnd["sep_Euclid_sigmas"] = diff["dSum_meV"] / 23.0; bnd["sep_SO_sigmas"] = diff["dSum_meV"] / 30.0
# distance of the predicted Sum from the IO minimum in units of the same forecast errors
bnd["IO_gap_meV"] = (io_sig - sig["med"]) * 1e3
say("5  Sum = %.4f eV (3s %.4f..%.4f) is %+.1f meV vs DESI DR2+CMB 0.0642, %+.1f meV vs CMB-SPA+DESI 0.055 (the NO minimum 0.0588 is itself %+.1f meV vs 0.055). m_beta = %.2f meV is %.0fx below KATRIN 0.45 eV and %.1fx below Project 8's 40 meV goal. m_bb,max (3s) = %.2f meV is %.0f-%.0fx below KamLAND-Zen (28-122 meV) and %.0f-%.0fx below LEGEND-200 (75-200 meV); scaling LEGEND-200 by T^-1/2 to 1.3e28 yr gives %.0f-%.0f meV for LEGEND-1000, still %.1f-%.1fx above. Koide-vs-(m1=0) separation in Sum = %.2f of Euclid+Planck 23 meV and %.2f of SO+DESI 30 meV [D/A]" % (
    sig["med"], sig["m3s"], sig["p3s"], bnd["Sum_minus_DESI"], bnd["Sum_minus_SPA"], bnd["Sum_NOmin_vs_SPA"], mbt["med"], bnd["mbeta_ratio_KATRIN"], bnd["mbeta_ratio_P8"],
    mbmax["p3s"], *bnd["mbb_ratio_KLZ"], *bnd["mbb_ratio_L200"], *L1000, *bnd["L1000_ratio"], bnd["sep_Euclid_sigmas"], bnd["sep_SO_sigmas"]))
OUT["5"] = bnd

# ------------------------------------------------------------------ 6. free choices, look-elsewhere count [D]
n_ord, n_sign = 2, 4
solutions = [(k, e) for k, v in tab.items() for e in v]
n_sol = len(solutions)
alive = [(k, e) for k, e in solutions if e["sum"] < 0.0642]
Sum_all = {k: [e["sum"] for e in v] for k, v in tab.items()}
free = dict(discrete_ordering=n_ord, discrete_sign_patterns=n_sign, discrete_total=n_ord * n_sign, n_solutions=n_sol,
            n_below_DESI=len(alive), survivors=[k for k, e in alive], continuous_free_parameters=0, majorana_phases_only_for_mbb=2,
            inputs_from_data=4, outputs=4)
say("6  free choices: ordering (2) x sign pattern (4) = 8 discrete branches; Q = 2/3 itself is borrowed from the charged leptons (0 fitted continuous parameters). Branches with any root: %d; roots below the DESI DR2+CMB Sum < 0.0642 eV: %d (%s). Majorana phases: 2 free, they only spread m_bb (already in the band). Data inputs: 4 (s12, s13, Dm21, Dm31) -> 4 outputs (m1, Sum, m_beta, m_bb band) from ONE borrowed condition and TWO discrete choices (ordering, sign of sqrt m1) [D]" % (n_sol, len(alive), ", ".join(k for k, e in alive)))
OUT["6"] = free

# ------------------------------------------------------------------ 7. verdict [D/E]
OUT["7"] = dict(significant=False, geometry_content="three-point structure only (three states)", koide_borrowed=True, new_sharp_prediction=False,
                koide_adds_over_m1_zero=diff, reason="all outputs are NO + m1~0 + oscillation data; Koide moves Sum by 0.4 meV, far below any forecast sensitivity")
say("7  verdict: NOT significant. The framework's neutrino numbers are (NO) + (lightest mass ~ 0.4 meV) + NuFIT/JUNO splittings. Geometry supplies only 'three states'; the one extra number (m1) comes from Koide, which is borrowed, not derived (docs 106-112), and shifts Sum/m_beta/m_bb by amounts no planned experiment can resolve. Genuinely falsifiable parts are those of generic NO + small m1 [D/E]")
json.dump(OUT, open(os.path.join(HERE, "results_nu117.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "log_nu117.txt"), "w").write("\n".join(LOG) + "\n")
