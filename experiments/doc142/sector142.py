"""Doc 142, part S: is the rate-1 squashing mode in an invariant (cohomogeneity-one) sector? Largest symmetric ansatz.
Originator: Shawn Dykes. Free, local. Criteria: criteria142.json (commit 444ab3f)."""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for p in ("doc137b", "doc137", "doc137c"): sys.path.insert(0, os.path.join(HERE, "..", p))
import rate2_137b as R
nk = R.nk; G = nk.G
RNG = np.random.default_rng(142)


def svals(M):
    return np.linalg.svd(M, compute_uv=False)


def rank_gap(s, tol=1e-8):
    s = np.asarray(s); smax = max(s.max(), 1e-300)
    nz = s[s > tol * smax]; z = s[s <= tol * smax]
    gap = (nz.min() / max(z.max(), 1e-300)) if len(z) and len(nz) else float("inf")
    return len(nz), float(gap)


def realify(cols):
    """cols: list of complex vectors -> real matrix (2n x k)"""
    return np.array([np.concatenate([c.real, c.imag]) for c in cols]).T


def stab(rho, v, gens):
    """real Lie-algebra stabiliser {sum c_i X_i : rho(X) v = 0}; returns (dim, gap, list of 4x4 generators)"""
    M = realify([rho(X) @ v for X in gens])
    u, s, vt = np.linalg.svd(M)
    s_full = np.zeros(len(gens)); s_full[:len(s)] = s
    rk, gap = rank_gap(s_full)
    null = vt[rk:]
    return len(gens) - rk, gap, [sum(c * X for c, X in zip(row, gens)) for row in null]


def span_rank(mats):
    return rank_gap(svals(realify([m.ravel() for m in mats])))[0] if mats else 0


def orbit_rank_cp3(gens, z):
    z = z / np.linalg.norm(z)
    P = np.eye(4) - np.outer(z, z.conj())
    M = realify([P @ (X @ z) for X in gens])
    return rank_gap(svals(M), 1e-9)


def generic_orbit(gens, n=50):
    rs = [orbit_rank_cp3(gens, RNG.normal(size=4) + 1j * RNG.normal(size=4)) for _ in range(n)]
    return max(r for r, _ in rs), min(g for _, g in rs if True), [r for r, _ in rs]


def main():
    out = {"originator": "Shawn Dykes"}
    gens = G.all                                    # sp(2), 10 real generators (4x4)
    assert span_rank(gens) == 10
    # ---------- S1 way 1: irrep of the mode and stabiliser of v0 ----------
    V, lab, cas = R.irrep(0, 2)
    v0 = R.null(np.vstack([V["f"](X) for X in R.CS]))
    assert v0.shape[1] == 1, v0.shape
    v0 = v0[:, 0]
    d0, g0, S0 = stab(V["f"], v0, gens)
    # positive control: trivial irrep (phi_C scaling direction): rho = 0 -> stab = sp(2)
    dpos, _, _ = stab(lambda X: np.zeros((1, 1)), np.ones(1), gens)
    # must-fail control: random vector of the 14
    vr = RNG.normal(size=V["dim"]) + 1j * RNG.normal(size=V["dim"])
    drand, grand, _ = stab(V["f"], vr, gens)
    # reality: v0 can be complex in this basis; also test the U(2)-invariance of v0 explicitly
    u2res = max(np.linalg.norm(V["f"](X) @ v0) for X in R.CS)
    S0_eq_U2 = span_rank(S0 + list(R.CS)) == span_rank(S0) == span_rank(list(R.CS))
    out["S1_way1"] = dict(irrep_label=str(lab), dim=V["dim"], casimir=cas, stab_dim=d0, stab_gap=g0,
                          U2_invariance_residual=float(u2res), stab_equals_U2_centraliser=bool(S0_eq_U2),
                          positive_control_trivial_stab_dim=dpos, must_fail_random_stab_dim=drand, must_fail_gap=grand)
    # ---------- S2 way 2: independent 5x5 model (Lambda^2_0 C^4 = V5) ----------
    r5 = [nk.V5(X) for X in gens]
    # invariant quadratic form Q on V5: rho^T Q + Q rho = 0
    Mq = np.vstack([np.kron(r.T, np.eye(5)) + np.kron(np.eye(5), r.T) for r in r5])   # acts on vec(Q) (column-major)
    Qv = R.null(Mq); assert Qv.shape[1] == 1
    Q = Qv[:, 0].reshape(5, 5, order="F"); Q = Q / np.sqrt(np.abs(np.linalg.det(Q)) ** (2 / 5))
    rCS = [nk.V5(X) for X in R.CS]
    # U(2)-commuting endomorphisms E of V5 that are Q-self-adjoint (E^T Q = Q E); vec column-major
    I5 = np.eye(5)
    rows = [np.kron(I5, r) - np.kron(r.T, I5) for r in rCS]                  # vec(rE - Er)
    Pt = np.zeros((25, 25))
    for i in range(5):
        for j in range(5): Pt[j + 5 * i, i + 5 * j] = 1                         # vec(E^T) = Pt vec(E)
    rows.append(np.kron(Q.T, I5) @ Pt - np.kron(I5, Q))                        # vec(E^T Q) - vec(Q E)
    Ev = R.null(np.vstack(rows))
    Es = [Ev[:, k].reshape(5, 5, order="F") for k in range(Ev.shape[1])]
    tl = [E - np.trace(E) / 5 * I5 for E in Es]
    tl_rank = span_rank(tl)
    Ebest = max(tl, key=np.linalg.norm)
    Ebest = Ebest / Ebest.flat[np.argmax(np.abs(Ebest))]                       # remove an overall complex phase
    ev = np.linalg.eigvals(Ebest)
    evr = np.sort(np.round(ev.real / np.abs(ev).max(), 6)); mult = {}
    for x in evr: mult[float(x)] = mult.get(float(x), 0) + 1
    # stabiliser in so(5) of the endomorphism: [rho(X), E] = 0
    Mst = realify([(r @ Ebest - Ebest @ r).ravel() for r in r5])
    rk5, gap5 = rank_gap(np.concatenate([svals(Mst), np.zeros(max(0, 10 - min(Mst.shape)))]))
    stab5 = 10 - rk5
    pred = sum(m * (m - 1) // 2 for m in mult.values())
    out["S2_way2_5x5"] = dict(u2_invariant_traceless_dim=tl_rank, eigen_multiplicities=list(mult.values()), eigenvalues=list(mult.keys()),
                              stab_dim_so5=stab5, gap=gap5, predicted_from_multiplicities=pred,
                              eigs_imag_max=float(np.abs(ev.imag).max()))
    # ---------- S2 cohomogeneity of stab(v0) ----------
    orb, gmin, _ = generic_orbit(S0)
    out["S2_cohomogeneity"] = dict(way1_numeric_generic_orbit_dim_CP3=orb, min_gap=gmin, cohomogeneity_CP3=6 - orb, cohomogeneity_cone=7 - orb,
                                   way2_analytic="S(O(2)xO(3)) on S4 in R2+R3: generic orbit S1xS2 (dim 3, cohomogeneity 1); stabiliser of a generic point "
                                                 "of S4 is SO(2) (rotations of R3 about the point's R3 component), acting on the twistor fibre S2 with "
                                                 "cohomogeneity 1. Total on CP3: 1 + 1 = 2, generic orbit dim 4; on the cone 3.")
    # ---------- cohomogeneity-one check: which subalgebras are transitive on CP3 ----------
    # sp(1)+sp(1): preserve C4 = span(e0,e2) + span(e1,e3) (OM pairs 0-2, 1-3)
    mask = np.zeros((4, 4), bool)
    for i in (0, 2):
        for j in (1, 3): mask[i, j] = mask[j, i] = True
    Mb = realify([X[mask] for X in gens])
    u, s, vt = np.linalg.svd(Mb); rkb = rank_gap(np.concatenate([s, np.zeros(10 - len(s))]))[0]
    so4 = [sum(c * X for c, X in zip(row, gens)) for row in vt[rkb:]]
    res_sub = {}
    for name, g in (("sp(2)", list(gens)), ("so(4)=sp(1)+sp(1)", so4), ("u(2)=so(2)+so(3) (centraliser of GEN)", list(R.CS)),
                    ("stab(v0)", S0), ("isotropy u(1)+sp(1)", list(G.h))):
        o, gm, _ = generic_orbit(g, 30)
        res_sub[name] = dict(dim=span_rank(g), generic_orbit_dim_CP3=o, transitive_on_CP3=bool(o == 6), min_gap=gm)
    # centraliser of sp(2) in sp(2): 0 (so no Sp(2)xU(1) inside Aut(phi_C))
    ad = realify([np.concatenate([(X @ Y - Y @ X).ravel() for Y in gens]) for X in gens])
    cent_dim = 10 - rank_gap(svals(ad))[0]
    out["S2_cohomogeneity_one"] = dict(subalgebras=res_sub, centraliser_of_sp2_dim=cent_dim,
                                       note="Connected subgroups of SO(5) = Sp(2)/Z2 of dimension >= 6 are conjugate to SO(4) or SO(5) [D, standard]; "
                                            "SU(3) (dim 8) is not a subgroup; Sp(2)xU(1) would need a nonzero centraliser. So the only cohomogeneity-one "
                                            "group preserving phi_C (with the vertex fixed) is Sp(2), whose invariant sector needs Casimir 0.")
    # ---------- S1 way 2(b): rate spectrum of the trivial sector via doc 137b analyse ----------
    V0, _, _ = R.irrep(0, 0)
    a0 = R.analyse(V0, [1.0, 0.0, -1.0])
    mus = a0["mu"]; rates = sorted(R.lam_from_mu(m) for m in mus if m > -1e-9)
    out["S1_way2b_trivial_sector"] = dict(homH_dims=a0["homH_dims"], mu=mus, rates_from_mu=rates,
                                          mu20_present=bool(any(abs(m - 20) < 1e-6 for m in mus)),
                                          rate_records={str(k): v for k, v in a0.get("rates", {}).items()} if isinstance(a0.get("rates"), dict) else None)
    inside = d0 == 10
    agree = (not inside) and (not out["S1_way2b_trivial_sector"]["mu20_present"]) and abs(cas) > 1e-6
    ctrl = dpos == 10 and drand == 0
    stab_agree = d0 == stab5 == pred
    out["verdict_S"] = ("IN_INVARIANT_SECTOR" if inside else "NOT_IN_INVARIANT_SECTOR") if (ctrl and stab_agree and (inside or agree) and g0 > 1e3) else "UNDETERMINED"
    json.dump(out, open(os.path.join(HERE, "results142_sector.json"), "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
    return out


if __name__ == "__main__":
    main()
