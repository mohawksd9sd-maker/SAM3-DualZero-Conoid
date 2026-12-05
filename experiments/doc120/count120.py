"""Doc 120: analytic Karigiannis-Lotay (KL, arXiv 1212.6457) style count for a circle-invariant G2 conifold M with one AC end
asymptotic to C(SU(3)/T^2) and three CS points modelled on C(CP^3) (the M-theory lift of the hexagonal (3,3,-3) toy's symmetric
triple point with one stack displaced).  No grid.  Parts:
  A. critical rates of both cones from the coclosed 2-form spectrum (homogeneous closed+coclosed 3-forms of order lam <-> coclosed
     2-form eigenvalue mu = (lam+3)(lam+4), derived below and in KL Prop 6.1), with real, U(1)-invariant, SO(2)xU(1)-invariant and
     displacement-sector (U(1)-charge 0, spin 1) dimensions;
  B. real structure of the displacement sector;
  C. topology of M from the IIA picture (Gysin + Mayer-Vietoris, linear algebra);
  D. the count against the pre-registered criteria (criteria120.json)."""
import itertools, json, math, os, sys
import numpy as np
from scipy.linalg import null_space
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "doc118"))
from links118 import build, reps, spectrum
# ---------------- A. critical rates with equivariant dimensions ----------------
def zero_weight(A_list, act, dim):
    """common kernel of act(X) for X in A_list (zero-weight space of a torus)."""
    M = np.vstack([act(X) for X in A_list]) if A_list else np.zeros((0, dim)); return null_space(M, rcond=1e-9) if len(M) else np.eye(dim)
def spin1_count(Z, act, su2):
    if Z.shape[1] == 0: return 0
    C = -sum(Z.conj().T @ act(t) @ act(t) @ Z for t in su2); ev = np.linalg.eigvalsh((C + C.conj().T) / 2)
    return int(np.sum(np.isclose(ev, 2.0, atol=1e-6)))
def rates_table(key, S, circle, torus2, su2=None, mu_max=12.0 + 1e-6):
    rows = []
    for lab, act, dim, cas in reps(key, S):
        Z1 = zero_weight([circle], act, dim); Z2 = zero_weight([circle, torus2], act, dim)
        s1 = spin1_count(Z1, act, su2) if su2 is not None else None
        for m in spectrum(S, act, dim, mu_max=mu_max):
            mu = max(m["mu"], 0.0); d = math.sqrt(1 + 4 * mu)
            rows.append(dict(rep=lab, mu=round(mu, 6), mult=m["mult"], gamma_mult=m["gamma_mult"], real_dim=m["mult"] * dim,
                             U1_dim=m["mult"] * Z1.shape[1], SO2U1_dim=m["mult"] * Z2.shape[1],
                             disp_dim=(m["mult"] * s1 if s1 is not None else None),
                             lam_plus=round((-7 + d) / 2, 6), lam_minus=round((-7 - d) / 2, 6)))
    return rows
def part_A():
    sp = build(); F, C = sp["F3"], sp["CP3"]
    Xb = 1j * np.diag([1, 1, -2]) / 3; T3 = 1j * np.diag([1, -1, 0]) / 2
    su2 = [1j * np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / 2, np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], complex) / 2, T3]
    Fr = rates_table("F3", F, Xb, T3, su2)
    Xc = 1j * np.diag([1, 1, -1, -1]) / 2
    # a second circle commuting with Xc inside sp(2): i diag(1,-1,-1,1)/2 (preserves Om = [[0,I],[-I,0]])
    Yc = 1j * np.diag([1, -1, -1, 1]) / 2
    assert np.abs(Yc.T @ C.Om4 + C.Om4 @ Yc).max() < 1e-12 and np.abs(Xc @ Yc - Yc @ Xc).max() < 1e-12
    Cr = rates_table("CP3", C, Xc, Yc)
    full = C.full(); ip = C.ip
    def cent(Xs):
        M = np.vstack([np.array([[ip(X @ E - E @ X, G) for E in full] for G in full]) for X in Xs]); return int(len(full) - np.linalg.matrix_rank(M, 1e-9))
    kill = dict(full=len(full), U1=cent([Xc]), SO2U1=cent([Xc, Yc]))
    # AC end: critical rates crossed going from (-4,-3) down to -7+eps: lam in (-7, -4], i.e. mu in [0, 12)
    ac_cross = [r for r in Fr if r["mu"] < 12 - 1e-6]
    ac_open = [r for r in Fr if abs(r["mu"]) > 1e-9 and r["mu"] < 12 - 1e-6]               # lam_minus in (-7,-4)
    ac_m4 = [r for r in Fr if abs(r["mu"]) < 1e-9]                                           # harmonic 2-forms -> lam = -4 (and -3)
    disp7 = [r for r in Fr if abs(r["mu"] - 12) < 1e-6 and r["gamma_mult"] > 0]
    cs_window = [r for r in Cr if -3 < r["lam_plus"] <= 1e-9 and r["mu"] > 1e-9]
    good_CP3 = all(r["gamma_mult"] == 0 for r in cs_window)
    return dict(F3_rows=Fr, CP3_rows=Cr, kill_CP3=kill, AC_open_crossings=ac_open, AC_minus4=ac_m4, displacement_sector_rate_minus7=disp7,
                CP3_window=cs_window, CP3_good=good_CP3,
                C_AC=dict(U1=sum(r["U1_dim"] for r in ac_open), SO2U1=sum(r["SO2U1_dim"] for r in ac_open), real=sum(r["real_dim"] for r in ac_open),
                          disp=sum(r["disp_dim"] for r in ac_open)),
                b2_F3_modes=sum(r["real_dim"] for r in ac_m4))
# ---------------- B. real structure of the displacement sector ----------------
def part_B():
    S = build()["F3"]; lab, act, dim, cas = [r for r in reps("F3", S) if r[0] == "(1,1)"][0]
    gens = S.full()
    # find S_ with conj(act(X)) S_ = S_ act(X) for all X (antilinear intertwiner J = S_ o conj)
    n = dim; rows = []
    for X in gens:
        A = act(X); rows.append(np.kron(np.eye(n), np.conj(A)) - np.kron(A.T, np.eye(n)))     # vec(conj(A) S - S A) = 0
    ns = null_space(np.vstack(rows), rcond=1e-9)
    Sm = ns[:, 0].reshape(n, n, order="F"); Sm = Sm / np.sqrt(abs(np.linalg.det(Sm)) ** (2 / n))
    sq = Sm @ np.conj(Sm); phase = sq[0, 0]
    real_type = bool(np.abs(sq - phase * np.eye(n)).max() < 1e-8 and phase.real > 0)
    Xb = 1j * np.diag([1, 1, -2]) / 3; T3 = 1j * np.diag([1, -1, 0]) / 2
    su2 = [1j * np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / 2, np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], complex) / 2, T3]
    Z = zero_weight([Xb], act, dim); C = -sum(Z.conj().T @ act(t) @ act(t) @ Z for t in su2); w, v = np.linalg.eigh((C + C.conj().T) / 2)
    D = Z @ v[:, np.isclose(w, 2.0, atol=1e-6)]                                              # displacement sector (complex 3-dim)
    # J(D) = Sm^{-1} conj(D)? from conj(A) Sm = Sm A: the antilinear map J v = Sm^{-1} conj(v)... check invariance of span
    JD = np.linalg.solve(Sm, np.conj(D)); P = D @ np.linalg.pinv(D)
    invariant = bool(np.abs(P @ JD - JD).max() < 1e-8)
    # real form: fixed points of J inside D -> real dimension
    # real-linear map on C^3 coordinates: v = D c, J v = D (M conj(c)) with M = pinv(D) JD
    Mj = np.linalg.pinv(D) @ JD; R = np.block([[Mj.real, Mj.imag], [Mj.imag, -Mj.real]])     # acting on (Re c, Im c)
    real_dim = int(np.sum(np.isclose(np.linalg.eigvals(R).real, 1.0, atol=1e-8) & np.isclose(np.linalg.eigvals(R).imag, 0, atol=1e-8)))
    return dict(rep=lab, dimV=dim, intertwiner_found=int(ns.shape[1]), J_squared_phase=[float(phase.real), float(phase.imag)], real_type=real_type,
                displacement_complex_dim=int(D.shape[1]), J_preserves_sector=invariant, displacement_real_dim=real_dim)
# ---------------- C. topology of M (IIA picture) ----------------
def sl_orientation_signs():
    """intersection signs of the calibrated planes e^{i theta}R^3 (theta = 0, pi/3, 2pi/3), each oriented so that Re(Omega)|L > 0
    up to the common phase: L_theta with orientation e^{i theta}(e1,e2,e3) has Omega| = e^{3 i theta}; flip one vector if negative."""
    def basis(t):
        B = [np.r_[math.cos(t) * e, math.sin(t) * e] for e in np.eye(3)]
        if math.cos(3 * t) < 0: B[0] = -B[0]
        return B
    th = [0, math.pi / 3, 2 * math.pi / 3]; s = {}
    for (i, j), lab in zip([(0, 1), (1, 2), (2, 0)], ["ab", "bc", "ca"]):
        s[lab] = int(np.sign(np.linalg.det(np.array(basis(th[i]) + basis(th[j])).T)))
    return s
def part_C():
    s = sl_orientation_signs()
    # Y = (big 6-ball minus 3 small balls) minus the brane locus F; F = 3 copies of (3-ball minus 2 balls) ~ S^2 v S^2.
    bY = {0: 1, 1: 0, 2: 3, 3: 0, 4: 3, 5: 0, 6: 0}          # Thom/Lefschetz sequence (doc text), H^5(X)=R^3 hit surjectively by H^2(F)=R^6
    # cup product e u: H^2(Y) -> H^4(Y), e = u_a + u_b + u_c, local model u_a u_b = s_ab g_ab (join S^5 = S^2 * S^2), u_a^2 = 0
    E = np.array([[s["ab"], s["ab"], 0], [0, s["bc"], s["bc"]], [s["ca"], 0, s["ca"]]])
    rk = int(np.linalg.matrix_rank(E)); det_formula = 2 * s["ab"] * s["bc"] * s["ca"]
    # Gysin for the circle bundle A -> Y with Euler class e
    eH0 = 1; eH2 = rk
    bA = {0: 1, 1: 0, 2: bY[2] - eH0, 3: bY[2] - eH2, 4: bY[4] - eH2, 5: bY[4], 6: 0}
    # Mayer-Vietoris M = A u N(F), A n N(F) ~ S^3-bundle over F;  b(F) = (3,0,6), b(F x S^3) = (3,0,6,3,0,6)
    bF = {0: 3, 2: 6}; bFS = {0: 3, 2: 6, 3: 3, 5: 6}
    b2M = bA[2] + bF[2] - bFS[2]                                # H^2(F) -> H^2(FxS^3) iso, so the degree-2 map is onto
    b3M = 0 + bA[3]                                             # coker of the onto degree-2 map is 0; plus ker(H^3(A) -> H^3(FxS^3)) <= b3(A)
    b4M_upper = bFS[3] + bA[4]
    # H^3(M, dinf) = coker(H^2(M) -> H^2(F3)) (+ ker into H^3(M)); bound and expected value
    T0_upper = 2 + b3M; T0_expected = 0                          # restriction of the brane-linking classes mod e is an isomorphism onto H^2(F3)
    # consistency of the local model with CP^3 = (circle bundle over S^5 minus two S^2) u 2 (S^2 x D^4)
    E2 = np.array([[1, 1]]); loc = dict(b3_A=2 - int(np.linalg.matrix_rank(E2)), b4_A=1 - int(np.linalg.matrix_rank(E2)))
    return dict(intersection_signs=s, e_cup_matrix=E.tolist(), e_cup_rank=rk, det_e_cup=int(round(np.linalg.det(E))), det_formula=det_formula,
                b_Y=bY, b_A=bA, b2_M=b2M, b3_M=b3M, b4_M_upper=b4M_upper, T0_upper=T0_upper, T0_expected=T0_expected, CP3_local_check=loc,
                euler_M_from_fixed_set=3 * 3)
# ---------------- D. the count ----------------
def part_D(A, C):
    req = dict(U1=3, SO2U1=1)
    out = {}
    for sec in ("U1", "SO2U1"):
        rows = []
        for T0 in sorted({C["T0_expected"], C["T0_upper"]}):
            for ups4 in (0, 2):
                for rate, Cac in (("-7+eps", A["C_AC"][sec]), ("(-6.772,-4)", 0), ("(-4,-3)", None)):
                    crossings = (Cac if Cac is not None else 0) + (ups4 if Cac is not None else 0)
                    # geometric moduli = topological term (framings cancel: they appear in vdim and are automatic for any solution)
                    excess = T0 - crossings - req[sec]
                    rows.append(dict(T0=T0, im_Upsilon4=ups4, AC_rate=rate, crossings=crossings, required=req[sec], excess=excess))
        out[sec] = rows
    worst = {sec: max(r["excess"] for r in out[sec] if r["AC_rate"] == "-7+eps") for sec in out}
    any_rate_U1 = max(r["excess"] for r in out["U1"])
    # KL Prop 6.4: for AC rates in (-3,0) the extra terms are im(Upsilon^3) (= 0, H^3(F3) = 0) and m_Sigma(lam) for lam in (-3,nu) (= 0 for F3)
    return dict(rates_minus3_to_0_extra=0, required=req, framing_per_point=A["kill_CP3"], table=out, best_case_excess_at_minus7=worst, best_case_excess_U1_any_rate=any_rate_U1)
def run():
    A = part_A(); B = part_B(); C = part_C(); D = part_D(A, C)
    crit = json.load(open(os.path.join(HERE, "criteria120.json")))
    P1 = all(v >= 0 for v in D["best_case_excess_at_minus7"].values())                # (P1 would also need every input proven)
    P2 = B["displacement_real_dim"] == 3 and B["real_type"] and B["J_preserves_sector"]
    within_framework_negative = all(v < 0 for v in D["best_case_excess_at_minus7"].values())
    verdict = dict(P1=bool(P1), P2=bool(P2), within_KL_framework="NEGATIVE" if within_framework_negative else "NOT NEGATIVE",
                   strict_preregistered="INCONCLUSIVE",
                   reason="every best-case excess is negative (U(1): %d, SO(2)xU(1): %d at rate -7+eps; U(1) negative at every rate: %d) ; the "
                          "unpinned topological and Upsilon^4 terms cannot flip it, but the count rests on the mixed CS/AC extension of KL and on the IIA topological model, "
                          "which the pre-registration lists as unproven ingredients" % (D["best_case_excess_at_minus7"]["U1"], D["best_case_excess_at_minus7"]["SO2U1"], D["best_case_excess_U1_any_rate"]),
                   cost_estimate="not produced (verdict is not POSITIVE)", significant=False)
    return dict(criteria=crit, A=A, B=B, C=C, D=D, verdict=verdict)
if __name__ == "__main__":
    r = run(); json.dump(r, open(os.path.join(HERE, "results120.json"), "w"), indent=1, default=str)
    A, B, C, D, V = r["A"], r["B"], r["C"], r["D"], r["verdict"]
    L = ["== doc 120: analytic KL-style count (criteria120.json pre-registered) ==", "", "-- A. critical rates --",
         "C(SU(3)/T^2), AC end: coclosed 2-form modes with mu <= 12 (rates lam+- = (-7 +- sqrt(1+4mu))/2):"]
    L += [f"   {x}" for x in A["F3_rows"]]
    L += ["C(CP^3), CS ends:"] + [f"   {x}" for x in A["CP3_rows"]]
    L += [f"CP^3 good (no gamma modes for lam in (-3,0]): {A['CP3_good']};  Killing fields of CP^3 (full, U(1)-commuting, torus-commuting): {A['kill_CP3']}",
          f"AC crossings in (-7+eps,-4): {A['C_AC']};  rate -4 (harmonic 2-forms of F3): {A['b2_F3_modes']} (SU(3)-invariant, spin 0)",
          "", "-- B. real structure of the rate -7 displacement sector --", f"   {B}",
          "", "-- C. topology of M (IIA model) --", f"   {C}", "", "-- D. count (geometric moduli minus constraints minus required) --"]
    for sec, rows in D["table"].items():
        L.append(f" {sec} (required {D['required'][sec]}):")
        L += [f"   {x}" for x in rows]
    L += [f"best-case excess at rate -7+eps: {D['best_case_excess_at_minus7']};  U(1) best case over all rates: {D['best_case_excess_U1_any_rate']}",
          "", f"== verdict: {json.dumps(V)}"]
    open(os.path.join(HERE, "log120.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
