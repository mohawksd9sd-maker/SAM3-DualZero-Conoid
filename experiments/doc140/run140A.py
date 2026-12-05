"""Doc 140 part A (three zeros + mode geometry) and B2 (sign of t). Originator: Shawn Dykes. Run detached; checkpoints to
/workspace/sam3-light-progress.txt; results to $WORK140/partA.json (assembled into results140.json by make140.py)."""
import sys, os, json, math, time
import numpy as np
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import light140 as L
WORK = os.environ.get("WORK140", "/workspace/sam3-light-work"); os.makedirs(WORK, exist_ok=True)
rng = np.random.default_rng(140)
out = {"originator": "Shawn Dykes"}


def save():
    json.dump(out, open(os.path.join(WORK, "partA.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))


def rand_Z(): return rng.normal(size=4) + 1j * rng.normal(size=4)


# ---------------- A1: three zeros ----------------
def A1():
    res = {}
    # way 1 (algebraic)
    U2 = L.R.CS
    res["way1_U2_invariance"] = float(max(np.abs(X.conj().T @ L.K + L.K @ X).max() for X in U2))         # X^+ K + K X = 0
    W = L.OM   # w = exp(pi/2 OMS) = OMS
    res["way1_w_flips"] = float(np.abs(W.conj().T @ L.K @ W + L.K).max())
    # j: Sigma(jZ) = (OM Zbar)^+ K (OM Zbar) = Z^T (OM^T K OM) Zbar -> need OM^T K OM = -K
    res["way1_j_flips"] = float(np.abs(L.OM.T @ L.K @ L.OM + L.K).max())
    ev = np.linalg.eigvalsh(L.K); res["way1_signature"] = ev.tolist()
    # brane links = GEN eigenspaces = Sigma = +-1 sets (max/min eigenspaces of K)
    res["way1_brane_links"] = "eigenspaces of K for +1 (z3=z4=0) and -1 (z1=z2=0) = GEN eigenspaces (doc 136 X1) = {Sigma=+1}, {Sigma=-1}"
    # fiber spread closed form s^2 = |x_par|^2 (derivation in doc; numerical check below)
    # way 2 (sampling)
    errs = dict(U2=0.0, w=0.0, j=0.0, brane_pm1=0.0, horiz=0.0, same_S2=0.0, antipodal=0.0, equator=0.0, spread=0.0, PN_fiber=0.0, notfiber=0.0)
    for _ in range(300):
        Z = rand_Z(); s0 = L.sigma(Z)
        g = expm(sum(c * X for c, X in zip(rng.normal(size=len(U2)), U2))); errs["U2"] = max(errs["U2"], abs(L.sigma(g @ Z) - s0))
        errs["w"] = max(errs["w"], abs(L.sigma(W @ Z) + s0)); errs["j"] = max(errs["j"], abs(L.sigma(L.jmap(Z)) + s0))
        # brane points
        Zb = np.concatenate([rand_Z()[:2], [0, 0]]); Zc = np.concatenate([[0, 0], rand_Z()[2:]])
        errs["brane_pm1"] = max(errs["brane_pm1"], abs(L.sigma(Zb) - 1), abs(L.sigma(Zc) + 1))
        # brane link tangent at Zb: directions (u,0) with u perp z; horizontal <=> orthogonal (FS) to the fiber direction jZb
        Zbn = Zb / np.linalg.norm(Zb); u = np.array([-np.conj(Zbn[1]), np.conj(Zbn[0]), 0, 0])
        errs["horiz"] = max(errs["horiz"], abs(np.vdot(L.jmap(Zbn), u)))
        # brane link is not a fiber: jZb is not on brane 1
        errs["notfiber"] = max(errs["notfiber"], 1 - abs(L.sigma(L.jmap(Zb)) - 1) / 2)
        # projection onto S4: x_anti = 0 for both links (same great S2), and the j-image of Zb is on brane 2 in the same fiber
        xc, xa = L.s4_point(Zb); errs["same_S2"] = max(errs["same_S2"], float(np.abs(xa).max()))
        F = L.fiber_basis(Zb); Kf = F.conj().T @ L.K @ F; evf = np.linalg.eigvalsh(Kf)
        errs["antipodal"] = max(errs["antipodal"], abs(evf[0] + 1), abs(evf[1] - 1))
        # equator: PN cuts the fiber {a Zb + b jZb} where |a| = |b|  (Sigma = |a|^2 - |b|^2)
        a = np.exp(1j * rng.uniform(0, 6.3)); Zq = F @ np.array([a, np.exp(1j * rng.uniform(0, 6.3))]); errs["equator"] = max(errs["equator"], abs(L.sigma(Zq)))
        # general fiber spread
        F = L.fiber_basis(Z); evf = np.linalg.eigvalsh(F.conj().T @ L.K @ F); xc, xa = L.s4_point(Z)
        errs["spread"] = max(errs["spread"], abs(evf[1] - math.sqrt(xc @ xc)), abs(evf[0] + math.sqrt(xc @ xc)))
        # fibers over the s = 0 circle: Z = (a, b, c, d) with x_par = 0 -> construct via Z + jZ mixing: take Z with K-compression zero
    # explicit PN fiber: x_par = 0 points: quaternionic lines through Z = (1, 0, 0, e^{i t}) type; search numerically
    best = None
    for t in np.linspace(0, 2 * np.pi, 13):
        for Zt in (np.array([1, 0, 0, np.exp(1j * t)]), np.array([0, 1, np.exp(1j * t), 0])):
            xc, xa = L.s4_point(Zt)
            if np.linalg.norm(xc) < 1e-12:
                F = L.fiber_basis(Zt)
                for _ in range(20):
                    c = rand_Z()[:2]; errs["PN_fiber"] = max(errs["PN_fiber"], abs(L.sigma(F @ c)))
                best = Zt
    res["PN_fiber_example"] = None if best is None else best.tolist()
    res["way2_max_errors"] = {k: float(v) for k, v in errs.items()}
    res["pass_"] = bool(res["way1_U2_invariance"] < 1e-12 and res["way1_w_flips"] < 1e-12 and res["way1_j_flips"] < 1e-12 and best is not None
                        and all(v < 1e-10 for k, v in errs.items() if k != "notfiber") and errs["notfiber"] < 1e-10)
    return res


# ---------------- A2: mode geometry ----------------
def gauge_range(md):
    """Rayleigh range of Q over span{eta, rate-lam gauge directions L_X phi_C} (Schur Gram matrices; full h incl. trace)"""
    homs = [md["Ahat"]] + md["gauge_homs"]; n = len(homs); dV = homs[0].shape[1]
    T = np.zeros((n, n), complex); P = np.zeros((n, n), complex)
    for col in range(dV):
        hs = [L.h_of(Hm[:, col])[0] for Hm in homs]
        for i in range(n):
            for j in range(n):
                prod = np.conj(hs[i]) * hs[j]; T[i, j] += prod.sum()
                Pr, Pv, Ph = L.P7["r"], L.P7["V"], L.P7["H"]
                tr = lambda h, Pp, k: np.trace(Pp @ h @ Pp) / k
                P[i, j] += np.conj(hs[i][0, 0]) * hs[j][0, 0] + np.conj(tr(hs[i], Pv, 2)) * tr(hs[j], Pv, 2) * 2 + np.conj(tr(hs[i], Ph, 4)) * tr(hs[j], Ph, 4) * 4
    T = (T + T.conj().T) / 2; P = (P + P.conj().T) / 2
    w, U = np.linalg.eigh(T); keep = w > 1e-10 * w.max(); Bm = U[:, keep] / np.sqrt(w[keep])
    ev, Y = np.linalg.eigh(Bm.conj().T @ P @ Bm); X = Bm @ Y
    return dict(Q_min=float(ev.min()), Q_max=float(ev.max()), eta_weight_in_Qmax_vector=float(abs(X[0, -1]) / np.linalg.norm(X[:, -1])), n_gauge=n - 1)


def mc_fractions(md, n=400):
    tot = {k: 0.0 for k in L.BLOCKS}; per = []
    prof = []; maxdiff_w2 = 0.0; imag = 0.0
    for i in range(n):
        Z = rand_Z(); g = L.g_for(Z, rng); X, err = L.alg_of(g)
        eta = L.section_value(md, X)
        k = np.argmax(np.abs(eta)); ph = eta[k] / abs(eta[k]); e = eta / ph; imag = max(imag, float(np.abs(e.imag).max() / np.abs(e).max()))
        h, v = L.h_of(e.real); bl, amps = L.blocks(h)
        for kk in L.BLOCKS: tot[kk] += bl[kk]
        per.append(bl)
        if i < 40:
            h2 = L.h_way2(e.real) / 2; maxdiff_w2 = max(maxdiff_w2, float(np.abs(h - h2).max() / max(np.abs(h).max(), 1e-300)))
        # profile: VV trace amplitude in the phase where the invariant vector is real (track the global phase via v0)
        prof.append((L.F14(Z), complex(amps["V"] * ph), complex(amps["H"] * ph), complex(amps["r"] * ph), L.sigma(Z), err))
    fr = L.fractions(tot)
    # standard errors of the fractions by the delta method (ratio of means)
    arr = np.array([[p[k] for k in L.BLOCKS] for p in per]); totals = arr.sum(1); mean_t = totals.mean()
    se = {}
    for j, kk in enumerate(L.BLOCKS):
        r = arr[:, j].mean() / mean_t; dev = (arr[:, j] - r * totals) / mean_t; se[kk] = float(dev.std(ddof=1) / math.sqrt(n))
    q = arr[:, [0, 3, 6]].sum(1); rq = q.mean() / mean_t; se["Q"] = float(((q - rq * totals) / mean_t).std(ddof=1) / math.sqrt(n))
    return fr, se, prof, maxdiff_w2, imag


def profile_fit(prof):
    F = np.array([p[0] for p in prof]); aV = np.array([p[1] for p in prof]); aH = np.array([p[2] for p in prof]); ar = np.array([p[3] for p in prof])
    c = np.vdot(F, aV) / np.vdot(F, F); resid = float(np.linalg.norm(aV - c * F) / np.linalg.norm(aV))
    rHV = float(np.linalg.norm(aH + aV / 2) / np.linalg.norm(aV))
    return dict(c=complex(c), fit_resid_vs_F14=resid, H_amp_plus_half_V_amp_rel=rHV, radial_amp_max=float(np.abs(ar).max()),
                alg_log_err=float(max(p[5] for p in prof)))


def fiber_constancy(md, n=30):
    """way 2 of 'fiber-constant': amplitude at Z and at other points of the same twistor fiber"""
    worst = 0.0
    for _ in range(n):
        Z = rand_Z(); F = L.fiber_basis(Z); vals = []
        for _ in range(4):
            Zp = F @ rand_Z()[:2]; g = L.g_for(Zp, rng); X, _ = L.alg_of(g)
            h, _ = L.h_of(L.section_value(md, X)); vals.append(L.blocks(h)[1]["V"])
        vals = np.array(vals); worst = max(worst, float(np.abs(vals - vals[0]).max() / max(np.abs(vals).max(), 1e-300)))
    return worst


def A2(modes):
    res = {}
    for name, (pq, lam) in modes.items():
        t = time.time(); md = L.mode_hom(pq, lam)
        fr, aux = L.schur_fractions(md["Ahat"])
        rec = dict(pq_code=pq, label_137b=str(md["lab"]), rate=lam, n_solutions=md["n_sol"], n_genuine=md["n_genuine"], gauge_rank=md["gauge_rank"],
                   way1_schur=fr, pi1_sq=aux["pi1_sq"], pi7_sq=aux["pi7_sq"], h0_sq=aux["h0_sq"],
                   n_homH0=len(md["b"][0]), n_U2_inv=int(md["v0"].shape[0] and 1))
        L.checkpoint(f"A2 {name}: way1 Q={fr['Q']:.6f} fractions={ {k: round(v, 6) for k, v in fr.items()} } ({time.time() - t:.0f}s)")
        frm, se, prof, w2, imag = mc_fractions(md, n=400)
        rec.update(way2_mc=frm, way2_se=se, way2_h_metric_derivative_rel_diff=w2, section_imag_after_phase=imag,
                   agree_3se={k: bool(abs(frm[k] - fr[k]) <= 3 * se[k] + 1e-12) for k in se})
        rec["profile"] = profile_fit(prof)
        if name == "rate1":
            rec["fiber_constancy_worst_rel"] = fiber_constancy(md)
            rec["gauge_range"] = gauge_range(md)
        L.checkpoint(f"A2 {name}: way2 Q={frm['Q']:.4f}+-{se['Q']:.4f}, h two-ways {w2:.1e}, profile resid {rec['profile']['fit_resid_vs_F14']:.1e}")
        res[name] = rec; out["A2"] = res; save()
    return res


def neg_control(n=200):
    md = L.mode_hom((0, 2), 1.0)
    b = md["b"]; homs = [L.A.emb(2, True) @ B for B in b[2]] + [L.A.emb(3, False) @ B for B in b[3]]
    Qs = []
    for _ in range(n):
        c = rng.normal(size=len(homs)) + 1j * rng.normal(size=len(homs)); Ah = sum(ci * H for ci, H in zip(c, homs))
        fr, _ = L.schur_fractions(Ah); Qs.append(fr["Q"])
    Qs = np.array(Qs)
    return dict(n=n, n_homs=len(homs), Q_mean=float(Qs.mean()), Q_std=float(Qs.std()), Q_min=float(Qs.min()), Q_max=float(Qs.max()))


def pos_control():
    errs = []; Qs = []
    for _ in range(20):
        a, b_ = rng.normal(size=2); c = -(a + 2 * b_) / 4
        h = np.zeros((7, 7)); h[0, 0] = a; h[1:, 1:] = b_ * L.PV6 + c * L.PH6
        eta = L.i_phi(h); hh, v = L.h_of(eta); bl, amps = L.blocks(hh); fr = L.fractions(bl)
        h2 = L.h_way2(eta) / 2
        errs.append(max(abs(amps["r"] - a), abs(amps["V"] - b_), abs(amps["H"] - c), float(np.abs(h2 - h).max()))); Qs.append(fr["Q"])
    return dict(max_recovery_err=float(max(errs)), Q_min=float(min(Qs)), pass_=bool(max(errs) < 1e-8 and min(Qs) > 1 - 1e-10))


# ---------------- B2: sign of t ----------------
def B2():
    md = L.mode_hom((0, 2), 1.0)
    # candidate symmetries fixing the base point [e1]: complex conjugation c (Sigma-preserving), j' = w o c (= j, Sigma-flipping) is
    # realised at e1 as k o j with k in Sp(2); w itself moves e1, so use w o (element of U(2)Sp... ) -> act on the invariant vector
    res = {}
    m = L.G.m
    def dmat(f):   # derivative on m in the G.m frame of a map X -> f(X) (real-linear)
        return np.array([[L.G.g(m[a], f(m[b])) for b in range(6)] for a in range(6)])
    # conjugation: X -> conj(X)
    Dc = dmat(lambda X: X.conj()); Mc = np.eye(7); Mc[1:, 1:] = Dc
    def pull(M, form):    # pullback of a 3-form by the linear map M (columns = images of basis vectors)
        T = L.A.full(form.real, 3) + 1j * L.A.full(form.imag, 3)
        T = np.einsum('ia,jb,kc,ijk->abc', M, M, M, T); return L.A.compress(T.real, 3) + 1j * L.A.compress(T.imag, 3)
    phi_c = pull(Mc, L.PHI0.astype(complex))
    sphi = float(np.real(np.vdot(L.PHI0, phi_c)) / (L.PHI0 @ L.PHI0)); res["conj_isometry_err"] = float(np.abs(Dc.T @ Dc - np.eye(6)).max())
    res["conj_phi_sign"] = sphi; res["conj_phi_resid"] = float(np.abs(phi_c - sphi * L.PHI0).max())
    # action on eta1: (c^* eta)(p) at p = [g e1] equals Mc^T-pullback of eta at c(p) = [conj(g) e1]
    worst = 0.0; signs = []
    for _ in range(40):
        X = sum(cc * b for cc, b in zip(rng.normal(size=10), L.nk.B))
        eta_p = L.section_value(md, X); eta_cp = L.section_value(md, X.conj())
        pulled = pull(Mc, eta_cp)
        k = np.argmax(np.abs(eta_p)); s = pulled[k] / eta_p[k]; signs.append(s)
        worst = max(worst, float(np.abs(pulled - s * eta_p).max() / np.abs(eta_p).max()))
    signs = np.array(signs)
    res["conj_eta_ratio_mean"] = complex(signs.mean()); res["conj_eta_ratio_spread"] = float(np.abs(signs - signs.mean()).max()); res["conj_eta_resid"] = worst
    # w: acts on the invariant vector (way 1 representation)
    wV = expm(np.pi / 2 * md["V"]["f"](L.R.OMS)); res["w_on_v0"] = complex(np.vdot(md["v0"], wV @ md["v0"]))
    # U(2) on v0: trivially +1 (invariant by construction)
    res["U2_on_v0"] = float(max(np.abs(md["V"]["f"](X) @ md["v0"]).max() for X in L.R.CS))
    # w on phi_C: w in Sp(2) preserves phi_C (Sp(2) acts by symmetries of the homogeneous structure)
    s_eta = res["conj_eta_ratio_mean"].real
    res["t_sign_under_conj"] = "t -> %+d t" % int(round(s_eta * sphi))
    res["sign_of_t_is_convention"] = bool(round(s_eta * sphi) == -1 or (res["w_on_v0"].real < 0))
    return res


if __name__ == "__main__":
    t0 = time.time()
    L.checkpoint("part A start")
    out["A1"] = A1(); save(); L.checkpoint(f"A1 pass={out['A1']['pass_']} errors={out['A1']['way2_max_errors']}")
    out["controls"] = dict(positive=pos_control()); save(); L.checkpoint(f"positive control {out['controls']['positive']}")
    out["B2"] = B2(); save(); L.checkpoint(f"B2 {out['B2']}")
    lam_22 = float(sys.argv[1]) if len(sys.argv) > 1 else None
    modes = {"rate1": ((0, 2), 1.0)}
    if lam_22: modes["rate2.17891"] = ((4, 0), lam_22)
    modes["rate4"] = ((0, 4), 4.0)
    modes["gauge0.6235"] = ((0, 2), float(sys.argv[2])) if len(sys.argv) > 2 else None
    modes["gauge1.6235"] = ((0, 2), float(sys.argv[3])) if len(sys.argv) > 3 else None
    modes = {k: v for k, v in modes.items() if v}
    A2(modes)
    out["controls"]["negative"] = neg_control(); save(); L.checkpoint(f"negative control {out['controls']['negative']}")
    out["secs"] = round(time.time() - t0, 1); save(); L.checkpoint(f"part A done ({out['secs']} s)")
