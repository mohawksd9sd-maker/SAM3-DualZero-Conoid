"""Doc 145 addendum 4: run L5d, gauge-control (and optional main) way 2 at level 5 with 250 points (seed 3), N = 128 vs 256,
double precision (D) and extended precision (X, numpy longdouble). Criteria: criteria145_level5_addendum4.json (commit f6f4c47).
usage: level5d_145.py validate | way2 TAG D|X | assemble. Originator: Shawn Dykes."""
import sys, os, json, time, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import stageB145 as B
A7 = B.A7; E7 = A7.E7
LD, CLD = np.longdouble, np.clongdouble

# ---------- extended-precision copy of the separately coded Hitchin map (way 2) ----------
_T = {}


def _tables():
    if not _T:
        W22, W43, IOT = B._wedge_tables()
        _T.update(W22=W22.astype(LD), W43=W43.astype(LD), IOT=IOT.astype(LD), EPS=B.EPS.astype(LD))
        ent = []                                            # (flat index, form position, sign) for the 3-form tensor
        for idx, t in enumerate(E7.basis[3]):
            for perm in itertools.permutations(range(3)):
                sgn = round(np.linalg.det(np.eye(3)[list(perm)]))
                ent.append((tuple(t[p] for p in perm), idx, sgn))
        _T["ent"] = ent
    return _T


def full3_ld(phi):
    P = np.zeros((7, 7, 7), CLD)
    for ijk, idx, s in _tables()["ent"]: P[ijk] = s * phi[idx]
    return P


def det_inv_ld(M):
    n = M.shape[0]; A = M.astype(CLD).copy(); I = np.eye(n, dtype=CLD); det = CLD(1)
    for c in range(n):
        p = c + int(np.argmax(np.abs(A[c:, c])))
        if p != c: A[[c, p]] = A[[p, c]]; I[[c, p]] = I[[p, c]]; det = -det
        piv = A[c, c]; det = det * piv; A[c] = A[c] / piv; I[c] = I[c] / piv
        for r in range(n):
            if r != c: f = A[r, c]; A[r] = A[r] - f * A[c]; I[r] = I[r] - f * I[c]
    return det, I


def theta_ld(phi):
    T = _tables(); phi = np.asarray(phi).astype(CLD)
    ip = np.einsum('iab,b->ia', T["IOT"], phi)
    four = np.einsum('xcy,ix,jy->ijc', T["W22"], ip, ip)
    Bm = np.einsum('ijc,cz,z->ij', four, T["W43"], phi) / LD(6)
    dB, _ = det_inv_ld(Bm)
    r9 = np.exp(np.log(dB) / LD(9)); g = Bm / r9
    dg, gi = det_inv_ld(g); sq = np.exp(np.log(dg) / LD(2))
    P = full3_ld(phi); Pu = np.einsum('ia,jb,kc,abc->ijk', gi, gi, gi, P, optimize=True)
    S = np.einsum('ijk,ijklmno->lmno', Pu, T["EPS"], optimize=True) * sq / LD(6)
    return np.array([S[t] for t in E7.basis[4]])


_cache = {"key": None, "ref": None, "vals": None}


def cauchy_ext(phis, n, Npts, rho):
    """2N-point evaluation once; the N-point coefficient uses every second point (the same points)."""
    if _cache["ref"] is not phis or _cache["key"] != (rho, Npts, n):
        full_n = 2 * Npts if _cache["ref"] is not phis else Npts
        # first call for a sample is the N-point call: evaluate all 2N points now
        M = 2 * Npts; rho = LD(rho); vals = []
        for k in range(M):
            z = rho * np.exp(CLD(2j) * LD(np.pi) * LD(k) / LD(M))
            ph = sum((z ** j) * np.asarray(p).astype(CLD) for j, p in enumerate(phis))
            vals.append(theta_ld(ph))
        _cache.update(ref=phis, key=(float(rho), Npts, n), vals=vals, M=M)
    vals = _cache["vals"]; M = _cache["M"]; rho = LD(rho)
    step = M // Npts; acc = np.zeros(35, CLD)
    for q in range(Npts):
        k = q * step
        acc += vals[k] * np.exp(-CLD(2j) * LD(np.pi) * LD(k) * LD(n) / LD(M))
    return (acc / LD(Npts) / rho ** n).astype(complex)


def validate():
    out = {}; rng = np.random.default_rng(11)
    # (i-a) Hitchin-map agreement on 6 random contour inputs of the level-2 main series
    etas = [B.load(f"main_eta{k}.pkl") for k in (1,)]
    smp = B.Sampler(B.sample_X(6, 5)); v1 = B.section_values(etas[0], smp)
    diffs = []
    for s in range(6):
        z = 0.1 * np.exp(2j * np.pi * rng.random()); ph = B.PHI0.astype(complex) + z * v1[s]
        a = B.theta_w2(ph); b = theta_ld(ph).astype(complex); diffs.append(float(np.abs(a - b).max() / np.abs(a).max()))
    out["theta_rel_diff_main_level1_inputs"] = diffs
    # (i-b) three level-5 gauge sample points
    et = [B.load(f"gauge_eta{k}.pkl") for k in range(1, 5)]; smp2 = B.Sampler(B.sample_X(3, 6)); vals = [B.section_values(e, smp2) for e in et]
    d5 = []
    for s in range(3):
        z = 0.1 * np.exp(2j * np.pi * rng.random()); ph = B.PHI0.astype(complex) + sum(z ** (k + 1) * v[s] for k, v in enumerate(vals))
        a = B.theta_w2(ph); b = theta_ld(ph).astype(complex); d5.append(float(np.abs(a - b).max() / np.abs(a).max()))
    out["theta_rel_diff_gauge_level5_inputs"] = d5
    # (i-c) level-2 Cauchy coefficient, X vs D vs way 1 (main series eta_1; levels via gauge etas at level 2)
    smp3 = B.Sampler(B.sample_X(2, 7)); e1, e2 = [B.load(f"gauge_eta{k}.pkl") for k in (1, 2)]
    v = [B.section_values(e, smp3) for e in (e1,)]
    from stageB145 import cauchy_coeff, series_poly
    cd = []
    for s in range(2):
        phis = [B.PHI0.astype(complex), v[0][s]]
        cX = cauchy_ext(phis, 2, 32, 0.2); cD = cauchy_coeff(phis, 2, 32, 0.2)
        cS = series_poly(phis, 2)[2]
        cd.append(dict(X_vs_D=float(np.abs(cX - cD).max() / np.abs(cD).max()), X_vs_series=float(np.abs(cX - cS).max() / np.abs(cS).max())))
    out["level2_cauchy"] = cd
    # (ii) timing on 20 evaluations
    ph = B.PHI0.astype(complex) + 0.05 * v1[0]
    t0 = time.time()
    for _ in range(20): theta_ld(ph)
    per = (time.time() - t0) / 20; out["secs_per_evaluation_X"] = per
    t0 = time.time()
    for _ in range(20): B.theta_w2(ph)
    out["secs_per_evaluation_D"] = (time.time() - t0) / 20
    out["projected_hours_gauge_X"] = per * 250 * 256 / 3600
    ok = max(diffs + d5) <= 1e-12 and all(c["X_vs_D"] <= 1e-12 and c["X_vs_series"] <= 1e-12 for c in cd) and out["projected_hours_gauge_X"] <= 3.0
    out["rule_i_theta"] = bool(max(diffs + d5) <= 1e-12); out["rule_i_cauchy"] = bool(all(c["X_vs_D"] <= 1e-12 and c["X_vs_series"] <= 1e-12 for c in cd))
    out["rule_ii_time"] = bool(out["projected_hours_gauge_X"] <= 3.0); out["X_feasible"] = bool(ok)
    json.dump(out, open(os.path.join(HERE, "results145_level5d_validation.json"), "w"), indent=1)
    B.log(f"L5d validate: {json.dumps(out)}"); return out


def way2(tag, mode):
    real_pk = B.pk
    B.pk = lambda name: real_pk(f"L5d_{mode}_{name}" if name.endswith("_way2_level5.json") else name)
    if mode == "X": B.cauchy_coeff = cauchy_ext
    B.cmd_way2(tag, 5, ns=250, seed=3, Npts=128)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "validate": validate()
    elif a[0] == "way2": way2(a[1], a[2])
