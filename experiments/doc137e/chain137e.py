"""Doc 137e way 1: the formal expansion phi = phi_C + sum t^k eta_k built order by order from sampled sections.
Originator: Shawn Dykes. Criteria: criteria137e.json (commit 308f18e)."""
import time, math
import numpy as np
import core137e as C
A = C.A; R = C.R; S2 = C.S2

_OPS = {}
def ops(irr):
    if irr["pq"] not in _OPS: _OPS[irr["pq"]] = C.link_ops(irr["V"])
    return _OPS[irr["pq"]]


def candidates(N, log=print):
    out = []
    for q in range(0, 2 * N + 1):
        for p in range(0, 2 * N + 1 - q, 2):
            irr = C.irrep_by_pq(p, q)
            if irr["inv"].shape[1] == 0: continue
            ops(irr); out.append(irr)
    return out


def eta1(lam1):
    V, lab, cas = R.irrep(0, 2)
    b, d = S2.link_ops(V)
    Ahat = S2.mode(V, b, d, lam1)
    v0 = R.null(np.vstack([V["f"](X) for X in R.CS]))[:, 0]
    key = (0, 2)
    irr = dict(V=V, lab=lab, cas=cas, inv=v0[:, None], pq=("eta1", round(lam1, 9)))
    C._IRR[irr["pq"]] = irr
    return C.Section([(irr, Ahat, np.ones(1))]), irr


def level(N, lam1, etas, smp, cands, D1, rng, n_random=3, shift=0.0):
    """returns eta_N section and per-sector records"""
    t0 = time.time()
    vals = [e.values(smp) for e in etas]                      # etas[k-1] = eta_k
    F = np.array([C.series_poly([C.PHI0] + [v[s] for v in vals], N)[N] for s in range(len(smp.Xs))])
    tser = time.time() - t0
    fitc, fres, cond = C.fit(F, smp, cands, {k: v for k, v in _OPS.items()})
    lam = N * lam1; recs = {}; terms = []
    Pa, Pb = A.split(4)
    for irr in cands:
        pq = irr["pq"]; b, d = _OPS[pq]
        for j, cc in fitc.get(pq, {}).items():
            s3, s4 = cc[3], cc[4]
            nrm = float(np.sqrt(np.sum(np.abs(s3) ** 2) + np.sum(np.abs(s4) ** 2)))
            if nrm < 1e-11: continue
            Am, rec, aux = C.solve_sector(irr, _OPS, D1, lam, s3, s4, n_random=n_random, rng=rng)
            if shift and rec["kernel_dim"]:
                K = R.null(aux["M"]); n2 = len(b[2])
                xk = K @ (shift * (rng.normal(size=K.shape[1]) + 1j * rng.normal(size=K.shape[1])))
                Am = Am + A.emb(2, True) @ S2.to_hom(b[2], xk[:n2]) + A.emb(3, False) @ S2.to_hom(b[3], xk[n2:])
            rec.update(src_coef_norm=nrm, casimir=irr["cas"], dim=irr["V"]["dim"])
            recs[f"{pq}#{j}"] = rec
            e = np.zeros(irr["inv"].shape[1], complex); e[j] = 1
            terms.append((irr, Am, e))
    return C.Section(terms), recs, dict(fit_residual=fres, fit_cond=cond, n_samples=len(smp.Xs), series_secs=round(tser, 1), secs=round(time.time() - t0, 1)), F, fitc
