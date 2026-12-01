#!/usr/bin/env python3
"""Honest Hilbert-Polya comparison: SAM-3 conoid Dirac spectrum vs Riemann zeta zeros.

Originator of SAM-3 / Dual-Zero: Shawn Dykes. Test script by Grok Bot for Shawn Dykes.

Operator: the repo's Hermitian Dirac operator (code/aps_hermitian.py,
build_hermitian_dirac) on the locked right-conoid metric
f = sqrt(u^2 + 4 l0^2 cos^2(2v)), l0 = 1, u in [-6,6], APS-style penalty 8 (module default).
No parameter is tuned toward the zeros. Zeros enter only as a comparison list.

Steps
 1. Zeros: Odlyzko's table zeros1 (first 100k), spot-checked against mpmath.zetazero.
 2. Dirac spectrum, desymmetrised by the exact symmetries of the discrete operator
    (Z4 shift v->v+pi/2, and P: psi(u,v)->sigma2 psi(-u,v)); R: psi(u,v)->sigma1 psi(u,-v)
    anticommutes with P and maps sector (k,p)->(-k,-p), so the independent
    sectors are (0,+),(1,+),(1,-),(2,+). Degeneracy forced by R is removed this way.
 3. Unfolding: zeros with the exact smooth Riemann-von Mangoldt term
    N(T)=theta(T)/pi+1 (no fit). Dirac: standard smooth polynomial fit (deg 3) of the staircase
    per sector (Weyl-law shape; this is the usual nuisance unfolding, not a fit to the zeros).
 4. Nearest-neighbour spacings vs Poisson, GOE/GUE/GSE Wigner surmises (KS test);
    spacing-ratio <r> (needs no unfolding).
 5. Direct value comparison under natural rescalings: (a) lambda_1 -> gamma_1,
    (b) equal count in window (lambda_N -> gamma_N). Controls: Poisson and GUE sequences.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse, stats, integrate

HERE = Path(__file__).resolve().parent
_REPO_CODE = Path(__file__).resolve().parents[2] / "code"
sys.path.insert(0, str(_REPO_CODE) if _REPO_CODE.exists() else "/workspace/sam3-work/code")
from aps_hermitian import Grid2D, build_hermitian_dirac, conoid_f, hermiticity_error  # noqa

RNG = np.random.default_rng(20261201)
N_ZEROS = 5000

# ---------------- zeros ----------------
def load_zeros(n=N_ZEROS):
    f = HERE / "zeros1.txt"
    if not f.exists():  # Odlyzko's public table of the first 100,000 zeros (not committed)
        import urllib.request
        urllib.request.urlretrieve("https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1", f)
    z = np.loadtxt(f)[:n]
    import mpmath
    mpmath.mp.dps = 20
    chk = [abs(float(mpmath.zetazero(k).imag) - z[k - 1]) for k in (1, 2, 10, 100, 1000)]
    return z, max(chk)

def unfold_zeros(t):
    import mpmath
    th = np.array([float(mpmath.siegeltheta(x)) for x in t])
    return th / np.pi + 1.0

# ---------------- surmises ----------------
def surmise_pdf(beta):
    if beta == 0:
        return lambda s: np.exp(-s)
    if beta == 1:
        return lambda s: np.pi / 2 * s * np.exp(-np.pi * s**2 / 4)
    if beta == 2:
        return lambda s: 32 / np.pi**2 * s**2 * np.exp(-4 * s**2 / np.pi)
    if beta == 4:
        return lambda s: 2**18 / (3**6 * np.pi**3) * s**4 * np.exp(-64 * s**2 / (9 * np.pi))

def surmise_cdf(beta):
    if beta == 0:
        return lambda s: 1 - np.exp(-np.asarray(s))
    pdf = surmise_pdf(beta)
    grid = np.linspace(0, 8, 8001)
    c = integrate.cumulative_trapezoid(pdf(grid), grid, initial=0)
    c /= c[-1]
    return lambda s: np.interp(s, grid, c)

ENS = {"Poisson": 0, "GOE": 1, "GUE": 2, "GSE": 4}
R_REF = {"Poisson": 0.38629, "GOE": 0.5307, "GUE": 0.5996, "GSE": 0.6744}  # Atas et al. 2013

def spacing_stats(spacings, ratios):
    s = np.asarray(spacings); s = s / s.mean()
    out = {"n_spacings": int(s.size), "mean_r": float(np.mean(ratios)), "n_ratios": int(len(ratios)),
           "frac_s_below_0.1": float(np.mean(s < 0.1)), "KS": {}}
    for name, b in ENS.items():
        D, p = stats.kstest(s, surmise_cdf(b))
        out["KS"][name] = {"D": float(D), "p": float(p)}
    out["best_KS"] = min(out["KS"], key=lambda k: out["KS"][k]["D"])
    return out

def ratios_of(levels):
    d = np.diff(np.sort(levels)); d = d[d > 0]
    return np.minimum(d[1:], d[:-1]) / np.maximum(d[1:], d[:-1])

def unfold_poly(levels, deg=3):
    x = np.sort(levels); n = np.arange(1, x.size + 1)
    c = np.polyfit(x, n, deg)
    return np.polyval(c, x)

# ---------------- Dirac sectors ----------------
def sector_blocks(Nu, Nv, aps=8.0, u_max=6.0):
    """Exact block-diagonalisation by Z4 (v->v+pi/2) and P (psi(u,v)->sigma2 psi(-u,v)).

    Bases are built analytically (sparse); blocks are verified below by
    checking the commutators of S and P with D.
    """
    assert Nu % 2 == 0 and Nv % 4 == 0
    grid = Grid2D(Nu=Nu, Nv=Nv, u_min=-u_max, u_max=u_max, periodic_u=False, periodic_v=True)
    D, u, v = build_hermitian_dirac(grid, lambda U, V: conoid_f(U, V), aps_strength=aps)
    n = D.shape[0]; M = Nv // 4
    I, J, Sg = np.meshgrid(np.arange(Nu), np.arange(Nv), np.arange(2), indexing="ij")
    I, J, Sg = I.ravel(), J.ravel(), Sg.ravel()
    src = (I * Nv + J) * 2 + Sg
    S = sparse.csr_matrix((np.ones(n), (((I * Nv + (J + M) % Nv) * 2 + Sg), src)), shape=(n, n))
    s2 = np.array([[0, -1j], [1j, 0]])
    P = sparse.csr_matrix((s2[1 - Sg, Sg], (((Nu - 1 - I) * Nv + J) * 2 + (1 - Sg), src)), shape=(n, n))
    comm = {"herm_err": hermiticity_error(D),
            "S_comm": float(sparse.linalg.norm(S @ D - D @ S)),
            "P_comm": float(sparse.linalg.norm(P @ D - D @ P)),
            "D_norm": float(sparse.linalg.norm(D))}
    w = np.exp(2j * np.pi / 4)
    blocks = {}
    ii, jj, ss = np.meshgrid(np.arange(Nu // 2), np.arange(M), np.arange(2), indexing="ij")
    ii, jj, ss = ii.ravel(), jj.ravel(), ss.ravel()
    ncol = ii.size
    for k in range(4):
        for lam_p, lab in ((+1, "+"), (-1, "-")):
            # c_s: s=0 -> i*lam, s=1 -> -i*lam  (P eigenvector partner coefficient)
            c = np.where(ss == 0, 1j * lam_p, -1j * lam_p)
            rows, cols, vals = [], [], []
            for q in range(4):
                ph = 0.5 * w ** (-k * q) / np.sqrt(2)
                jq = jj + q * M
                rows += [((ii * Nv + jq) * 2 + ss), (((Nu - 1 - ii) * Nv + jq) * 2 + (1 - ss))]
                cols += [np.arange(ncol)] * 2
                vals += [np.full(ncol, ph), ph * c]
            B = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, ncol))
            H = (B.getH() @ D @ B).toarray()
            if k == 0 and lab == "+":
                comm["basis_orth_err"] = float(abs((B.getH() @ B - sparse.eye(ncol)).toarray()).max())
                comm["P_eig_err"] = float(sparse.linalg.norm(P @ B - lam_p * B))
            blocks[f"({k},{lab})"] = np.linalg.eigvalsh(0.5 * (H + H.conj().T))
            del H
    # find which sectors are exactly degenerate copies of each other
    keys = list(blocks); dup = {}
    for a_i, a in enumerate(keys):
        for b in keys[:a_i]:
            if b in dup:
                continue
            if np.max(np.abs(np.sort(blocks[a]) - np.sort(blocks[b]))) < 1e-8:
                dup[a] = b; break
    comm["degenerate_sector_copies"] = dup
    indep = {k: v for k, v in blocks.items() if k not in dup}
    du = 2 * u_max / (Nu - 1)
    return indep, blocks, comm, du

def reg2(x):
    """Dual-Zero Reg2 pairing (a_2n + a_2n+1)/2 of an ordered sequence (doc 18)."""
    m = x.size // 2 * 2
    return 0.5 * (x[0:m:2] + x[1:m:2])

def dirac_analysis(Nu, Nv):
    t0 = time.time()
    indep, blocks, comm, du = sector_blocks(Nu, Nv)
    lam_cut = 0.6 / du  # well below the central-difference band top (1/du) and the APS-penalty modes
    res = {"Nu": Nu, "Nv": Nv, "du": du, "lambda_cut": lam_cut, "symmetry_checks": comm, "sectors": {}}
    pooled = {"raw": ([], []), "reg2": ([], [])}
    for lab, ev in indep.items():
        for sgn, name in ((1, "pos"), (-1, "neg")):
            x = np.sort(sgn * ev[(sgn * ev > 1e-9) & (sgn * ev < lam_cut)])
            if x.size < 60:
                continue
            for var, y in (("raw", x), ("reg2", reg2(x))):
                pooled[var][0].append(np.diff(unfold_poly(y))); pooled[var][1].append(ratios_of(y))
            d = np.diff(x)
            res["sectors"][f"{lab}{name}"] = {"n_levels": int(x.size), "lambda_min": float(x[0]), "lambda_max": float(x[-1]),
                                             "frac_gaps_below_1pct_of_mean": float(np.mean(d < 0.01 * d.mean()))}
    res["pooled_raw"] = spacing_stats(np.concatenate(pooled["raw"][0]), np.concatenate(pooled["raw"][1]))
    res["pooled_reg2"] = spacing_stats(np.concatenate(pooled["reg2"][0]), np.concatenate(pooled["reg2"][1]))
    full = np.sort(np.concatenate([ev[(ev > 1e-9) & (ev < lam_cut)] for ev in blocks.values()]))
    nn = np.arange(1, full.size + 1); sel = slice(full.size // 10, full.size)
    res["weyl_exponent_N_vs_lambda"] = float(np.polyfit(np.log(full[sel]), np.log(nn[sel]), 1)[0])
    res["n_positive_full"] = int(full.size)
    res["seconds"] = time.time() - t0
    return res, full

# ---------------- direct comparison ----------------
def direct_compare(lam, gam):
    N = min(lam.size, gam.size)
    lam, gam = lam[:N], gam[:N]
    out = {"N": int(N)}
    for name, scale in (("lambda1_to_gamma1", gam[0] / lam[0]), ("lambdaN_to_gammaN", gam[-1] / lam[-1])):
        x = lam * scale
        rel = np.abs(x - gam) / gam
        out[name] = {"scale": float(scale), "median_rel_err": float(np.median(rel)),
                     "max_rel_err": float(rel.max()), "within_1pct": int(np.sum(rel < 0.01)),
                     "first5_scaled": [float(a) for a in x[:5]]}
    # nearest-zero test for scaled levels, vs random uniform control in the same window
    x = lam * (gam[-1] / lam[-1])
    def mean_nn(pts):
        j = np.clip(np.searchsorted(gam, pts), 1, N - 1)
        return float(np.mean(np.minimum(np.abs(pts - gam[j - 1]), np.abs(pts - gam[j]))))
    ctrl = [mean_nn(RNG.uniform(gam[0], gam[-1], N)) for _ in range(20)]
    out["mean_dist_to_nearest_zero"] = mean_nn(x)
    out["uniform_random_control_mean_dist"] = float(np.mean(ctrl))
    return out


# ---------------- sensitivity check: Wilson term (NOT the repo operator) ----------------
def wilson_blocks(Nu, Nv, r=1.0, aps=8.0, u_max=6.0):
    """Repo Hermitian conoid Dirac + standard Wilson term r*sigma3*(lattice Laplacian)/2.

    Central differences produce fermion doublers (extra low-lying species). A Wilson
    term lifts them to the cutoff. This is a sensitivity check on whether the
    Poisson/clustered statistics are just doubling; it changes the operator and breaks P,
    so only the Z4 sectors are used. Not part of SAM-3.
    """
    grid = Grid2D(Nu=Nu, Nv=Nv, u_min=-u_max, u_max=u_max, periodic_u=False, periodic_v=True)
    D, u, v = build_hermitian_dirac(grid, lambda U, V: conoid_f(U, V), aps_strength=aps)
    n = D.shape[0]; M = Nv // 4
    du = u[1] - u[0]; dv = v[1] - v[0]
    U, V = np.meshgrid(u, v, indexing="ij"); f = conoid_f(U, V)
    rows, cols, vals = [], [], []
    idx = lambda i, j, s: (i * Nv + j) * 2 + s
    sz = (1.0, -1.0)
    for i in range(Nu):
        for j in range(Nv):
            for (ii, jj, wgt) in ((i + 1, j, 1 / du), (i - 1, j, 1 / du),
                                  (i, (j + 1) % Nv, 2.0 / ((f[i, j] + f[i, (j + 1) % Nv]) * dv)),
                                  (i, (j - 1) % Nv, 2.0 / ((f[i, j] + f[i, (j - 1) % Nv]) * dv))):
                if not (0 <= ii < Nu):
                    continue
                for s in range(2):
                    c = 0.5 * r * sz[s] * wgt
                    rows += [idx(i, j, s), idx(i, j, s)]; cols += [idx(i, j, s), idx(ii, jj, s)]; vals += [c, -c]
    Wt = sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))
    Dw = D + 0.5 * (Wt + Wt.getH())
    w = np.exp(2j * np.pi / 4)
    I, J0, Sg = np.meshgrid(np.arange(Nu), np.arange(M), np.arange(2), indexing="ij")
    I, J0, Sg = I.ravel(), J0.ravel(), Sg.ravel(); ncol = I.size
    blocks = {}
    for k in range(4):
        rr, cc, vv = [], [], []
        for q in range(4):
            rr.append((I * Nv + J0 + q * M) * 2 + Sg); cc.append(np.arange(ncol)); vv.append(np.full(ncol, 0.5 * w ** (-k * q)))
        B = sparse.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(n, ncol))
        H = (B.getH() @ Dw @ B).toarray()
        blocks[f"({k})"] = np.linalg.eigvalsh(0.5 * (H + H.conj().T)); del H
    keys = list(blocks); dup = {}
    for a_i, a in enumerate(keys):
        for b in keys[:a_i]:
            if b not in dup and np.max(np.abs(blocks[a] - blocks[b])) < 1e-8:
                dup[a] = b; break
    return {k: v for k, v in blocks.items() if k not in dup}, blocks, dup, du

def wilson_analysis(Nu, Nv):
    indep, blocks, dup, du = wilson_blocks(Nu, Nv)
    lam_cut = 0.6 / du
    sp, rr, info = [], [], {}
    for lab, ev in indep.items():
        for sgn, name in ((1, "pos"), (-1, "neg")):
            x = np.sort(sgn * ev[(sgn * ev > 1e-9) & (sgn * ev < lam_cut)])
            if x.size < 30:
                continue
            # check for residual exact Kramers-type pairs inside a sector
            d = np.diff(x)
            info[f"{lab}{name}"] = {"n": int(x.size), "frac_gaps_below_1pct_of_mean": float(np.mean(d < 0.01 * d.mean()))}
            sp.append(np.diff(unfold_poly(x))); rr.append(ratios_of(x))
    return {"Nu": Nu, "Nv": Nv, "degenerate_sector_copies": dup, "sectors": info,
            "pooled": spacing_stats(np.concatenate(sp), np.concatenate(rr))}

def main():
    t0 = time.time()
    z, chk = load_zeros()
    print("zeros loaded; max |table - mpmath| =", chk, flush=True)
    uz = unfold_zeros(z)
    zstats = spacing_stats(np.diff(uz), ratios_of(z))
    print("zeta:", zstats["best_KS"], zstats["KS"]["GUE"], zstats["mean_r"], flush=True)
    # controls
    gue = []
    for _ in range(4):
        A = RNG.normal(size=(600, 600)) + 1j * RNG.normal(size=(600, 600)); H = (A + A.conj().T) / 2
        e = np.linalg.eigvalsh(H)[150:450]; gue.append(np.diff(unfold_poly(e, 5)))
    pois = np.sort(RNG.uniform(0, 1, 3000))
    ctrl = {"GUE_matrices": spacing_stats(np.concatenate(gue), np.concatenate([ratios_of(np.cumsum(g)) for g in gue])),
            "Poisson": spacing_stats(np.diff(pois) * 3000, ratios_of(pois))}
    results = {"zeros": {"n": int(z.size), "table_vs_mpmath_maxabs": chk, "range": [float(z[0]), float(z[-1])],
                         "spacing": zstats}, "controls": ctrl, "dirac": []}
    for Nu, Nv in ((48, 64), (64, 96), (80, 128), (96, 192)):
        print("Dirac", Nu, Nv, flush=True)
        r, full = dirac_analysis(Nu, Nv)
        r["direct_vs_zeros"] = direct_compare(full, z)
        # Dual-Zero Reg2 pairing of the ordered tower, (a_2n + a_2n+1)/2, as a variant
        r["direct_vs_zeros_Reg2_tower"] = direct_compare(reg2(full), z)
        results["dirac"].append(r)
        print(json.dumps({k: r[k] for k in ("n_positive_full", "weyl_exponent_N_vs_lambda", "symmetry_checks")}),
              r["pooled_raw"]["best_KS"], r["pooled_raw"]["mean_r"], r["pooled_reg2"]["best_KS"], r["pooled_reg2"]["mean_r"], flush=True)
    results["wilson_sensitivity"] = []
    for Nu, Nv in ((64, 96), (80, 128)):
        w = wilson_analysis(Nu, Nv); results["wilson_sensitivity"].append(w)
        print("Wilson", Nu, Nv, w["pooled"]["best_KS"], w["pooled"]["mean_r"], w["degenerate_sector_copies"], flush=True)
    results["runtime_s"] = time.time() - t0
    (HERE / "results.json").write_text(json.dumps(results, indent=1))
    print("done", results["runtime_s"])

if __name__ == "__main__":
    main()
