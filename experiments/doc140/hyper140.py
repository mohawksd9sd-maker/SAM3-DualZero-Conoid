"""Doc 140 part C (infinitesimal / hyperreal reading of the rate-4 resonance) and B1 (size of t). Originator: Shawn Dykes.
Inputs: doc 137e level-4 data (resonant sector, code label (0,4) = doc-137b (4,0)), copied read-only into $WORK140."""
import sys, os, json, math, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc137e")); sys.path.insert(0, HERE)
WORK = os.environ.get("WORK140", "/workspace/sam3-light-work")
os.environ["WORK137E"] = WORK
import core137e as C
S2 = C.S2; R = C.R
PROG = "/workspace/sam3-light-progress.txt"


def checkpoint(msg):
    open(PROG, "a").write(time.strftime("%Y-%m-%d %H:%M:%S %Z") + " doc140 " + msg + "\n"); print(msg, flush=True)


def load():
    rec = pickle.load(open(os.path.join(WORK, "irr_0_4.pkl"), "rb"))
    b, d = rec["b"], rec["d"]
    lv = pickle.load(open(os.path.join(WORK, "main_level4.pkl"), "rb"))
    cc = lv["fitc"][(0, 4)][0]; s3, s4 = cc[3], cc[4]
    f0, D1, H = pickle.load(open(os.path.join(WORK, "derivs.pkl"), "rb"))
    Tp = C.theta_prime_hom(b, D1)
    return b, d, s3, s4, Tp, lv["sectors"]["(0, 4)#0"]


def system(b, d, s3, s4, Tp, lam, src_lam=None):
    n2, n3, n4 = len(b[2]), len(b[3]), len(b[4]); src_lam = lam if src_lam is None else src_lam
    D3 = S2.d_cone(d, 3, lam, n2, n3); D4 = S2.d_cone(d, 4, lam, n3, n4); D4s = S2.d_cone(d, 4, src_lam, n3, n4)
    M = np.vstack([D3, D4 @ Tp]); rhs = np.concatenate([np.zeros(D3.shape[0]), -D4s @ np.concatenate([s3, s4])])
    Mp = np.vstack([S2.d_cone_dlam(d, 3, n2, n3), S2.d_cone_dlam(d, 4, n3, n4) @ Tp])
    return M, rhs, Mp


def null(Mx, tol=1e-9):
    u, s, vh = np.linalg.svd(Mx); r = int((s > tol * s.max()).sum()); return vh[r:].conj().T, u[:, r:], s


def main():
    t0 = time.time(); out = {"originator": "Shawn Dykes", "sector": "code (0,4) = doc-137b (4,0), the resonant rate-4 sector of doc 137e"}
    b, d, s3, s4, Tp, rec137e = load()
    M, rhs, Mp = system(b, d, s3, s4, Tp, 4.0)
    Kn, Uc, sv = null(M)
    out["kernel_dim"], out["cokernel_dim"] = int(Kn.shape[1]), int(Uc.shape[1])
    out["doc137e_recorded"] = {k: rec137e[k] for k in ("kernel_dim", "cokernel_dim", "residual_lstsq", "log_residual_lstsq")}
    Cm = Uc.conj().T @ Mp @ Kn
    u, s, vh = np.linalg.svd(Cm); out["coker_pairing_singular_values"] = s.tolist()
    kappa = Kn @ vh[0].conj()                       # genuine direction (orthogonal to the gauge part of the kernel)
    # fix the phase of kappa: largest component real positive (convention, reported)
    k = np.argmax(np.abs(kappa)); kappa = kappa * abs(kappa[k]) / kappa[k]
    # ---- way 1: the doc 137e log-ansatz system ----
    big = np.vstack([np.hstack([M, Mp]), np.hstack([np.zeros_like(M), M])])
    sol, *_ = np.linalg.lstsq(big, np.concatenate([rhs, np.zeros_like(rhs)]), rcond=None)
    n = M.shape[1]; xA, xB = sol[:n], sol[n:]
    res1 = float(np.linalg.norm(big @ sol - np.concatenate([rhs, np.zeros_like(rhs)])) / np.linalg.norm(rhs))
    beta1 = complex(np.vdot(kappa, xB)); gauge_part_B = float(np.linalg.norm(xB - beta1 * kappa) / np.linalg.norm(xB))
    out["way1"] = dict(log_residual=res1, beta=beta1, B_norm=float(np.linalg.norm(xB)), B_off_genuine_rel=gauge_part_B, MxB=float(np.linalg.norm(M @ xB)))
    checkpoint(f"C way1: log residual {res1:.2e}, beta {beta1:.12g}, |B| {np.linalg.norm(xB):.6g}")
    # ---- way 2b: residue (Lyapunov-Schmidt) formula ----
    Ck = Uc.conj().T @ Mp @ kappa; beta_res = complex(np.vdot(Ck, Uc.conj().T @ rhs) / np.vdot(Ck, Ck))
    cons = float(np.linalg.norm(Uc.conj().T @ rhs - beta_res * Ck) / np.linalg.norm(Uc.conj().T @ rhs))
    out["way2_residue"] = dict(beta=beta_res, range_consistency=cons, rel_diff_vs_way1=float(abs(beta_res - beta1) / abs(beta1)))
    checkpoint(f"C way2 residue: beta {beta_res:.12g}, rel diff {abs(beta_res - beta1) / abs(beta1):.1e}")
    # ---- way 2a: detuned solves eps -> 0 (consistent detuning: source and operator at 4 + eps) ----
    rows = []
    for eps in [1e-2, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4, 5e-5, 2e-5, 1e-5, -1e-3, -1e-4]:
        Me, re_, _ = system(b, d, s3, s4, Tp, 4.0 + eps)
        x, *_ = np.linalg.lstsq(Me, re_, rcond=None); r = float(np.linalg.norm(Me @ x - re_) / np.linalg.norm(re_))
        rows.append(dict(eps=eps, residual=r, eps_beta=complex(eps * np.vdot(kappa, x)), x_norm=float(np.linalg.norm(x))))
    pos = [r for r in rows if r["eps"] > 0]
    # Richardson on eps*beta(eps) = beta + c1 eps + ...: pairs (2e-4, 1e-4) and (2e-5, 1e-5)
    def rich(e1, e2):
        a = next(r for r in pos if r["eps"] == e1)["eps_beta"]; c = next(r for r in pos if r["eps"] == e2)["eps_beta"]
        return complex((e1 * c - e2 * a) / (e1 - e2))
    b_r1, b_r2 = rich(2e-4, 1e-4), rich(2e-5, 1e-5)
    out["way2_detuned"] = dict(rows=rows, richardson_coarse=b_r1, richardson_fine=b_r2,
                               rel_diff_vs_way1=float(abs(b_r2 - beta1) / abs(beta1)), max_residual=float(max(r["residual"] for r in rows)))
    checkpoint(f"C way2 detuned: Richardson beta {b_r2:.12g}, rel diff {abs(b_r2 - beta1) / abs(beta1):.1e}, max residual {max(r['residual'] for r in rows):.1e}")
    # ---- exact infinitesimal calculation: Laurent series in a genuine infinitesimal eps (field R((eps))) ----
    n2, n3, n4 = len(b[2]), len(b[3]), len(b[4])
    _, rhs_p_dummy, _ = system(b, d, s3, s4, Tp, 5.0); rhs_p = rhs_p_dummy - rhs        # d rhs / d lam (rhs is affine in lam)
    # two orders (eps^-1, eps^0) of (M + eps Mp)(x_{-1}/eps + x_0 + ...) = rhs + eps rhs_p:
    #   eps^-1: M x_{-1} = 0 ;  eps^0: M x_0 + Mp x_{-1} = rhs   (this IS the doc 137e log-ansatz system, A = x_0, B = x_{-1})
    Z = np.zeros_like(M)
    L2 = np.vstack([np.hstack([M, Z]), np.hstack([Mp, M])]); r2 = np.concatenate([np.zeros_like(rhs), rhs])
    xs, *_ = np.linalg.lstsq(L2, r2, rcond=None); rl2 = float(np.linalg.norm(L2 @ xs - r2) / np.linalg.norm(r2))
    beta_l = complex(np.vdot(kappa, xs[:n]))
    # third order eps^1: M x_1 + Mp x_0 = rhs_p  -> is the detuned problem consistent beyond leading order?
    L3 = np.vstack([np.hstack([M, Z, Z]), np.hstack([Mp, M, Z]), np.hstack([Z, Mp, M])]); r3 = np.concatenate([np.zeros_like(rhs), rhs, rhs_p])
    x3, *_ = np.linalg.lstsq(L3, r3, rcond=None); rl3 = float(np.linalg.norm(L3 @ x3 - r3) / np.linalg.norm(r3))
    out["laurent_infinitesimal"] = dict(two_order_residual=rl2, beta=beta_l, rel_diff_vs_way1=float(abs(beta_l - beta1) / abs(beta1)),
                                        three_order_residual=rl3,
                                        note="exact computation in the field of formal Laurent series in a genuine infinitesimal eps. The eps^-1 and eps^0 "
                                             "equations are identical to the doc 137e log system (A = x_0, B = x_{-1}); the eps^1 equation is NOT solvable "
                                             "(the consistently detuned problem is itself inconsistent at O(eps), matching the O(eps) residuals of the real "
                                             "detuned solves), so the infinitesimal reading carries no information that could fix the free A.")
    checkpoint(f"C Laurent: two-order residual {rl2:.1e}, beta {beta_l:.12g}; three-order residual {rl3:.2e} (detuned problem inconsistent at O(eps))")
    # ---- C2: tip direction at infinitesimal radius ----
    rng = np.random.default_rng(1404); worst = []
    for _ in range(5):
        Afree = xA + Kn @ (rng.normal(size=Kn.shape[1]) + 1j * rng.normal(size=Kn.shape[1])) * 10
        for ld in [-1e2, -1e4, -1e8]:
            v = Afree + ld * xB; v = v / np.linalg.norm(v)
            ph = np.vdot(-xB / np.linalg.norm(xB), v); worst.append((ld, float(1 - abs(ph))))
    out["C2_tip_direction"] = dict(rows=worst, note="1 - |<v/|v|, -B/|B|>| for random free A at log(delta) = -1e2, -1e4, -1e8")
    # ---- B1: dilation r -> c r shifts A by log(c) B; check the level-4 equation stays solved ----
    b1 = []
    for c in [0.1, 0.5, 2.0, 10.0]:
        xA2 = xA + math.log(c) * xB
        b1.append(dict(c=c, residual=float(np.linalg.norm(M @ xA2 + Mp @ xB - rhs) / np.linalg.norm(rhs))))
    out["B1_dilation"] = dict(rows=b1, MxB=float(np.linalg.norm(M @ xB) / np.linalg.norm(xB)))
    checkpoint(f"B1 dilation residuals {[r['residual'] for r in b1]}")
    out["secs"] = round(time.time() - t0, 1)
    json.dump(out, open(os.path.join(WORK, "partC.json"), "w"), indent=1, default=lambda o: [o.real, o.imag] if isinstance(o, complex) else (o.tolist() if hasattr(o, "tolist") else str(o)))
    return out


if __name__ == "__main__":
    main()
