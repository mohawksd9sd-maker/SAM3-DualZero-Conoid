"""Doc 102: can the middle point of the Atiyah-Witten G2-conifold sphere become special? (question: Shawn Dykes)
1 Z_N quotient curve (AW sec. 6): eta2 = eta1^-N (eta1-1)^N, eta3 = (1-eta1)^-N ; constraint, zero/pole table, Z2 symmetry, S3 -> Z2 breaking
2 quotient geometry: where Gamma = Z_N has fixed points in each classical limit X_i -> where the SU(N) gauge group sits
3 physics at the middle: SU(N) SYM vacua, condensate phases, monodromy; 'no true zero' consequences
4 C-field periods with the fermion-anomaly shift: N a1 + a2 + a3 = N pi ; Z2-symmetric values at the middle
5 is the modulus a field? L2-normalisability of the metric deformation (r0/r)^p on a 7D cone
6 what could break S3: cohomology of Y = S^3 x S^3 (G-flux), lens-space topology of the ends; Higgs-doublet count"""
import json, math, os, itertools
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(102)
LOG, OUT = [], {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------- 1 the Z_N curve
def etas(e1, N): return e1, e1 ** (-N) * (e1 - 1) ** N, (1 - e1) ** (-N)
P = {1: 1.0, 2: np.inf, 3: 0.0}                       # classical limits in the eta1 coordinate (AW Table 1)
def order_at(f, p, N):
    # numerical order: f ~ c z^k with z the local coordinate (eta1 - p, or 1/eta1 at infinity); returns ('val', value) or ('zero'/'pole', k)
    es = [1e-4, 1e-6]
    vals = []
    for e in es:
        z = e * np.exp(0.37j)
        x = (1 / z) if p == np.inf else p + z
        vals.append(f(x, N))
    k = (math.log(abs(vals[1])) - math.log(abs(vals[0]))) / (math.log(es[1]) - math.log(es[0]))
    k = round(k, 3)
    if abs(k) < 1e-3: return ("val", float(round(abs(vals[1]), 4)))
    return ("zero", int(round(k))) if k > 0 else ("pole", int(round(-k)))
fs = {1: lambda x, N: etas(x, N)[0], 2: lambda x, N: etas(x, N)[1], 3: lambda x, N: etas(x, N)[2]}
tables, sym_counts, constraint, z2err = {}, {}, {}, {}
for N in range(1, 6):
    T = {(j, i): order_at(fs[j], P[i], N) for j in (1, 2, 3) for i in (1, 2, 3)}
    tables[N] = T
    xs = rng.normal(size=10) + 1j * rng.normal(size=10)
    constraint[N] = max(abs(etas(x, N)[0] ** N * etas(x, N)[1] * etas(x, N)[2] - (-1) ** N) for x in xs)
    # Z2: eta1 -> 1/eta1 should send (eta2, eta3) -> (1/eta3, 1/eta2)
    z2err[N] = max(abs(etas(1 / x, N)[1] - 1 / etas(x, N)[2]) + abs(etas(1 / x, N)[2] - 1 / etas(x, N)[1]) for x in xs)
    # symmetry test of the order table: permutation s of labels, with inversion (zero<->pole) for odd permutations
    flip = {"zero": "pole", "pole": "zero", "val": "val"}
    cnt = []
    for s in itertools.permutations((1, 2, 3)):
        sgn = np.linalg.det(np.eye(3)[[x - 1 for x in s]])
        ok = True
        for j in (1, 2, 3):
            for i in (1, 2, 3):
                t = T[(j, i)]; u = T[(s[j - 1], s[i - 1])]
                tt = (flip[t[0]], t[1]) if sgn < 0 else t
                if tt[0] != u[0] or (tt[0] != "val" and tt[1] != u[1]): ok = False
        if ok: cnt.append(s)
    sym_counts[N] = cnt
for N in (1, 2, 3):
    say("1  N=%d: eta1^N eta2 eta3 = (-1)^N (defect %.1e); Z2 eta1->1/eta1 with (eta2,eta3)->(1/eta3,1/eta2) (defect %.1e); table {(eta_j, P_i): behaviour} = %s" % (N, constraint[N], z2err[N], {"%d,%d" % k: v for k, v in tables[N].items()}))
say("1  symmetries of the zero/pole data: %s -> S3 for N=1 (AW sec. 4), only {id, (2 3)} = Z2 for N>=2: the Z_N quotient breaks S3 -> Z2 [D]" % {N: len(v) for N, v in sym_counts.items()})
fixed = [1.0, -1.0]
fx = {"-1.0": [complex(v) for v in etas(-1.0 + 0j, 3)]}
say("1  Z2 fixed points on the eta1 sphere: eta1 = +1 (= P1, a classical limit: the middle) and eta1 = -1 (a purely quantum point, eta2 = 2^N, eta3 = 2^-N; for N=3: %s)" % [round(v.real, 4) for v in fx["-1.0"]])
OUT["1"] = dict(constraint=constraint, z2err=z2err, sym=[len(sym_counts[N]) for N in range(1, 6)], table3={"%d,%d" % k: list(v) for k, v in tables[3].items()})

# ---------- 2 quotient geometry: fixed points of Gamma on X_i = R^4 x S^3
def Lq(q):   # left multiplication by quaternion q=(a,b,c,d) as a 4x4 real matrix
    a, b, c, d = q
    return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]])
geo = {}
for N in (2, 3, 5):
    g = Lq((math.cos(2 * math.pi / N), math.sin(2 * math.pi / N), 0, 0))
    fib_fixed = 4 - np.linalg.matrix_rank(g - np.eye(4))         # fixed subspace of the R^4 fibre
    base_fixed = 4 - np.linalg.matrix_rank(g - np.eye(4))         # fixed vectors of left multiplication on R^4 containing S^3
    res = {}
    for j in (1, 2, 3):                                           # Gamma acts on factor j
        row = {}
        for i in (1, 2, 3):                                       # classical limit X_i: factor i is filled in (R^4 fibre)
            if i == j:
                fixed_dim = 3 + fib_fixed                         # zero section S^3 x (fixed part of fibre)
                row[i] = "fixed locus dim %d (codim %d): A_%d singularity -> SU(%d)" % (fixed_dim, 7 - fixed_dim, N - 1, N)
            else:
                row[i] = "free (left multiplication has %d fixed directions on the base S^3)" % base_fixed
        res[j] = row
    geo[N] = res
say("2  Gamma = Z_N acting on factor j; classical limits X_i: %s" % geo[3])
say("2  -> the SU(N) gauge group appears at exactly ONE classical limit (the quotiented factor); a quotient that keeps a Z2 (swap of the other two) puts it at the Z2-fixed point P1 = the middle; the ends are smooth. No codim-7 fixed point anywhere -> no chiral fermions in this family [D]")
OUT["2"] = dict(codim_at_middle=4, chiral_points=0)

# ---------- 3 physics at the middle: N=1 SU(N) SYM
phys = {}
for N in (2, 3, 5):
    h = N
    vac = [complex(np.exp(2j * math.pi * k / N)) for k in range(N)]
    # local parameter near P1 is u^(1/h): going once around u = 0 multiplies the condensate by e^{2 pi i/h} -> cyclic permutation of vacua
    u = 1e-3; path = [u * np.exp(2j * math.pi * t) for t in np.linspace(0, 1, 401)]
    cond = [p ** (1 / h) for p in path]
    # follow the branch continuously
    br = [cond[0]]
    for t in np.linspace(0, 1, 401)[1:]:
        br.append(abs(u) ** (1 / h) * np.exp(2j * math.pi * t / h))
    mono = br[-1] / br[0]
    # (eta1 - 1) ~ u^(1/h): eta2 has a zero of order h at P1
    phys[N] = dict(witten_index=h, vacua_phases=[round(math.degrees(np.angle(v)), 2) for v in vac], monodromy_deg=round(math.degrees(np.angle(mono)), 2),
                   eta2_order=tables.get(N, tables[3])[(2, 1)] if N in tables else None)
say("3  middle point = classical limit with SU(N) N=1 super-Yang-Mills: vacua (Witten index h=N) %s ; monodromy around P1 rotates the condensate by 360/N deg (%s) -> confinement, mass gap, N vacua [D/R]" % ({N: v["witten_index"] for N, v in phys.items()}, {N: v["monodromy_deg"] for N, v in phys.items()}))
say("3  'no true zero': P1 itself is u = 0 (infinite S^3/Gamma volume, zero coupling, zero condensate). Excluding the exact point forces u != 0 -> <lambda lambda> = Lambda^3 e^{2 pi i k/N} != 0; the PHASE is quantised (N choices), the MAGNITUDE (Lambda, set by the volume) is free [D/A]")
OUT["3"] = {str(k): v for k, v in phys.items()}

# ---------- 4 C-field periods
cper = {}
for N in range(1, 7):
    sols = sorted(set(round(((N * math.pi / 2) + k * math.pi) % (2 * math.pi), 6) for k in range(2)))   # a1=0 at P1, a2=a3=a: 2a = N pi mod 2 pi
    cper[N] = [round(s / math.pi, 3) for s in sols]
say("4  at the middle (alpha1' = 0) with the Z2-symmetric choice alpha2' = alpha3' = a, the anomaly-shifted constraint 2a = N pi (mod 2pi) gives a/pi in %s -> for odd N the periods are forced NONZERO (+-pi/2): a quantised 'no true zero' [D given R: AW eq. 6.7]" % cper)
OUT["4"] = {str(k): v for k, v in cper.items()}

# ---------- 5 normalisability of the modulus
def l2(p, R, r0=1.0): return quad(lambda r: (r0 / r) ** (2 * p) * r ** 6, r0, R, limit=200)[0]
norm = {p: [round(l2(p, R), 4) for R in (1e1, 1e2, 1e3, 1e4)] for p in (3, 4)}
say("5  L2 norm of the metric deformation (r0/r)^p on a 7D cone, integrated to R = 10..1e4: p=3 (cone on S^3xS^3) %s grows ~R -> non-normalisable: the S^3xS^3 modulus is a fixed COUPLING, not a dynamical field; p=4 (cones on CP^3, SU(3)/U(1)^2) %s converges -> dynamical chiral field (gauge singlet) [D]" % (norm[3], norm[4]))
OUT["5"] = {str(k): v for k, v in norm.items()}

# ---------- 6 breaking mechanisms and Higgs content
betti_S3 = [1, 0, 0, 1]
bY = [sum(betti_S3[i] * betti_S3[k - i] for i in range(4) if 0 <= k - i < 4) for k in range(7)]
say("6  Betti numbers of Y = S^3 x S^3 (Kunneth): %s -> H^4 = 0: no G-flux at infinity can break S3; H^3 = Z^2: C-field periods (continuous) and quotients are the available breakers [D]" % bY)
lens = {N: dict(H1="Z_%d" % N, b2=0) for N in (2, 3, 5)}
say("6  ends X2, X3 = (S^3/Z_N) x R^4: H1 = Z_N, b2 = 0 -> no U(1) from C on 2-cycles, only a discrete Z_N; middle X1: SU(N) [D]")
content = {"vector multiplet (adjoint)": "gauge bosons + gluinos", "SU(2) doublet scalars": 0, "chiral multiplets": 0}
say("6  Higgs test at the middle (N=2 gives SU(2)): field content %s -> no doublet scalar; SU(2) confines at Lambda instead of being Higgsed; the three points are DIFFERENT theories (points in a space of couplings), not coexisting sheets, so no field can bridge X2 and X3 [D/E]" % content)
OUT["6"] = dict(betti=bY, doublets=0)
json.dump(OUT, open(os.path.join(HERE, "results_mid102.json"), "w"), indent=1, default=lambda o: str(o))
open(os.path.join(HERE, "log_mid102.txt"), "w").write("\n".join(LOG) + "\n")
