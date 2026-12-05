"""Doc 125: is there a fourth distinguished point? (three-zero picture: Shawn Dykes). Free, < 1 s."""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W = np.exp(2j * np.pi / 3)
E3 = np.exp(1j * np.pi / 3)


def CR(z1, z2, z3, z4):
    return (z1 - z3) * (z2 - z4) / ((z2 - z3) * (z1 - z4))


def jinv(l):
    return 256 * (1 - l + l * l)**3 / (l * l * (1 - l)**2)


def special(l, tol=1e-9):
    for name, v in [("-1", -1), ("2", 2), ("1/2", 0.5), ("e^{i pi/3}", E3), ("e^{-i pi/3}", np.conj(E3))]:
        if abs(l - v) < tol:
            return name
    return None


def triple(beta):
    """junction L0 at w = 1, the pair +-0 at w = exp(+-2 i beta) (mirror w -> conj w)."""
    return np.exp(2j * beta), np.exp(-2j * beta), 1.0 + 0j


def mobius_to_std(p, j, m):
    """f with f(p) = 0, f(j) = 1, f(m) = inf, and its inverse."""
    f = lambda z: (z - p) * (j - m) / ((z - m) * (j - p))
    c = (j - m) / (j - p)
    finv = lambda x: (x * m - c * p) / (x - c)
    return f, finv


def F1(beta):
    p, m, j = triple(beta)
    return CR(p, m, j, -1.0 + 0j)


def F2(beta):
    p, m, j = triple(beta)
    f, finv = mobius_to_std(p, j, m)
    out = []
    for fx in (E3, np.conj(E3)):          # fixed points of x -> 1/(1 - x), the 3-cycle 0 -> 1 -> inf -> 0
        F = finv(fx)
        assert abs(f(F) - fx) < 1e-9
        out.append(CR(p, m, j, F))
    return out


def F3(beta):
    p, m, j = triple(beta)
    return CR(p, m, j, 0j)


def run():
    betas = np.linspace(0.05, np.pi / 2 - 0.05, 241)
    hexb = np.pi / 3
    res = {}
    # F1: second fixed point of the mirror (x = -1, theta = pi/2)
    f1 = np.array([F1(b) for b in betas])
    res["F1"] = dict(point="w = -1 (theta = pi/2), x = M(-1) = -1",
                     CR_hex=str(np.round(F1(hexb), 12)), j_hex=float(np.real(jinv(F1(hexb)))),
                     max_dev_from_minus1_over_beta=float(np.max(np.abs(f1 + 1))),
                     canonical=True, tautological=bool(np.max(np.abs(f1 + 1)) < 1e-9), pins=False)
    # F2: Z3 (order-3 Mobius) fixed points
    f2 = np.array([F2(b) for b in betas])
    res["F2"] = dict(CR_hex=[str(np.round(v, 12)) for v in F2(hexb)],
                     j_hex=[float(abs(jinv(v))) for v in F2(hexb)],
                     max_dev_over_beta=float(max(np.max(np.abs(f2[:, 0] - np.conj(E3))), np.max(np.abs(f2[:, 1] - E3)))),
                     canonical=True, tautological=True, pins=False)
    res["F2"]["tautological"] = bool(res["F2"]["max_dev_over_beta"] < 1e-9)
    # F3: branch points of the CY phase map w -> w^3 (w = 0; w = inf gives the conjugate value)
    f3 = np.array([F3(b) for b in betas])
    closed = np.max(np.abs(f3 + np.exp(-2j * betas)))
    jvals = np.abs(jinv(f3))
    sl = np.abs(np.sin(3 * betas))
    jzero_betas = betas[jvals < 1e-6].tolist()
    res["F3"] = dict(CR_formula="-exp(-2 i beta)", closed_form_err=float(closed),
                     CR_hex=str(np.round(F3(hexb), 12)), special_hex=special(F3(hexb)), j_hex=float(abs(jinv(F3(hexb)))),
                     beta_with_j0_on_grid=jzero_betas,
                     j0_iff_SL=bool(all((abs(jinv(F3(b))) < 1e-6) == (abs(np.sin(3 * b)) < 1e-9) for b in list(betas) + [hexb])),
                     canonical=True, tautological=False,
                     pins="beta = pi/3 only, which is the special Lagrangian condition already forced by standard geometry (doc 123 item b); no new constraint, and no a/eps",
                     source="Calabi-Yau phase (standard geometry), not the three-zero picture")
    # F4: doc 124 probe tangent at the crossing = theta = pi/2 = F1
    res["F4"] = dict(tangent_theta_deg=90.0, w=-1, same_as="F1", CR=str(np.round(F1(hexb), 12)),
                     caveat="probe artefact: the backreacted tip is expected to be the C(CP3) cone (no tangent plane)",
                     canonical=False, tautological=True, pins=False)
    # F5: scale-carrying data
    tri = [W**0, W, W**2]                              # doc 121 CP3 triangle, equilateral for every a (side 2 sqrt3 |a|)
    cr_tri_c = CR(tri[0], tri[1], tri[2], 0j)
    a_over_eps = np.geomspace(0.01, 100, 9)
    kappa = 0.5                                        # eps = 1, q = 1/2
    d = 2 * np.sqrt(3) * a_over_eps                    # distance between crossings
    cr_rad = kappa / d                                 # CR(0, inf; kappa, d)
    cr_off = kappa / (3 * kappa / 8)                    # CR(0, inf; kappa, offset) = 8/3
    res["F5"] = dict(triangle_with_centroid_CR=str(np.round(cr_tri_c, 12)), triangle_special=special(cr_tri_c),
                     triangle_independent_of_a=True,
                     radial_CR_kappa_over_d=dict(zip([f"{v:.3g}" for v in a_over_eps], [float(v) for v in cr_rad])),
                     a_over_eps_needed_for=dict(CR_2=float(kappa / 2 / (2 * np.sqrt(3))), CR_half=float(kappa / 0.5 / (2 * np.sqrt(3)))),
                     selected_dynamically=False,
                     reason="doc 122 Q2: translations (hence a) free at O(eps); doc 124 probe offset 3 kappa/8 is independent of a",
                     offset_over_core_CR=float(cr_off), offset_special=special(cr_off), j_offset=float(jinv(cr_off)),
                     canonical="triangle: yes but tautological (equilateral for all a); radial: choice of points is arbitrary",
                     pins=False)
    # F6: the numbers as points
    res["F6"] = dict(I=3 * np.sqrt(3) / 8, I_equals_sin_cubed_pi_over_3=bool(abs(3 * np.sqrt(3) / 8 - np.sin(np.pi / 3)**3) < 1e-15),
                     kink=3 / 16, three=float(abs(1 - W)**2),
                     note="numbers, not points; turning them into points needs an arbitrary convention; I = sin^3(pi/3) just re-encodes the hexagonal angle",
                     canonical=False, pins=False)
    any_pin = False
    res["verdict"] = dict(fourth_point_exists=True,
                          canonical_points=["F1: x = -1 (mirror's second fixed point), CR = -1, j = 1728",
                                            "F2: x = exp(+-i pi/3) (Z3 points), CR = exp(+-i pi/3), j = 0",
                                            "F3: w = 0/inf (CY phase branch points), CR = -exp(-2 i beta), j = 0 iff beta = pi/3"],
                          pins_anything_new=any_pin,
                          a_over_eps_pinned=False, significant=False)
    ok = (res["F1"]["tautological"] and res["F2"]["tautological"] and res["F3"]["j0_iff_SL"]
          and res["F3"]["special_hex"] == "e^{i pi/3}" and closed < 1e-12 and not any_pin)
    res["verdict"]["all_checks_pass"] = bool(ok)
    json.dump(res, open(os.path.join(HERE, "results125.json"), "w"), indent=1, default=str)
    L = ["doc 125 results (three-zero picture: Shawn Dykes)",
         f"F1 mirror fixed point x=-1: CR {res['F1']['CR_hex']}, j {res['F1']['j_hex']:.1f}; same for all beta (max dev {res['F1']['max_dev_from_minus1_over_beta']:.1e}) -> tautological",
         f"F2 Z3 points: CR {res['F2']['CR_hex']}, |j| {res['F2']['j_hex']}; same for all beta (dev {res['F2']['max_dev_over_beta']:.1e}) -> tautological",
         f"F3 CY phase branch point w=0: CR = -exp(-2i beta) (err {closed:.1e}); hex CR {res['F3']['CR_hex']} ({res['F3']['special_hex']}), j=0 iff sin 3beta = 0: {res['F3']['j0_iff_SL']} -> re-encodes SL pi/3",
         f"F4 probe core tangent theta=pi/2 = F1 (probe artefact)",
         f"F5 CP3 triangle+centroid CR {res['F5']['triangle_with_centroid_CR']} ({res['F5']['triangle_special']}) for every a; radial CR kappa/d free in a/eps; offset/core 8/3 (j={res['F5']['j_offset']:.2f}, not special)",
         f"F6 I = sin^3(pi/3): {res['F6']['I_equals_sin_cubed_pi_over_3']}",
         f"fourth point exists: yes (canonical F1/F2/F3); pins anything new: no; a/eps pinned: no; significant: no; all checks pass: {ok}"]
    open(os.path.join(HERE, "log125.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
