"""Doc 160 tests (originator: Shawn Dykes): x = -1 matter-vev points in the supergravity toy."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc160")
sys.path.insert(0, _d)
import sugra160 as S  # noqa: E402
R = json.load(open(os.path.join(_d, "results160.json")))


def test_recorded_status_is_honest():
    assert R["significant"] is False
    assert R["controls"] == {"C1": True, "C2": False, "C3": True, "C4": True} and R["P1"] is False
    assert R["planted_C2"]["recovered"] == 0 and R["planted_C2"]["recovered_up_to_flat_directions_post_hoc"] == 4


def test_generic_fluxes_have_matter_vev_points_but_none_at_half():
    for v in ("V1", "V5", "V3s"):
        p = R["parts"][v]
        assert p["fraction_with_matter_vev"] == 1.0 and p["pos_half"] == 0 and p["pos_zero"] > 0
    assert R["parts"]["V3"]["n_sol"] == 0 and R["parts"]["V4"]["n_sol"] == 0


def test_tuned_relation_brings_half_back_not_selected():
    p = R["parts"]["V2"]
    assert p["pos_half"] > 0 and p["pos_zero"] > 0
    for v in ("C3_V1", "C3_V2"):
        assert R["parts"][v]["pos_half"] == 0          # single image: no half-period points


def test_codimensions():
    for v, q in R["pinned_family"].items():
        assert all(pt["codim"]["codim"] == 1 for pt in q["points"])
    route = R["theta_route"]
    assert route["frac_W_zero"] == route["frac_N_zero"] and any(c["codim"] == 5 for c in route["pinned_codims"])


def test_global_dynamic_T_has_no_point():
    q = R["Q3_global_dynamic_T"]
    assert q["samples_with_matter_vev"] == 0 and q["all_agree"] and R["C1_global_fixed_T"]["positions"] == [0.5]


def test_symmetry_odd_combination_independent():
    # Phi -> T1 - Phi with T0 -> T0 - 2k Phi + k T1 is a symmetry at N_D = -k N0; independent recomputation of the odd F-combination
    rng = np.random.default_rng(3)
    m = S.Model(c=0.7, N0=1.3, Na=(0.6, 0.9, 0.4), ND=-S.K_OPEN * 1.3)
    for _ in range(5):
        x = S.start(rng); z = x[:8] + 1j * x[8:]; z[4] = z[1] / 2; x = np.r_[z.real, z.imag]
        f, W, Y, Z = m.F(x)
        assert abs(f[4] + S.K_OPEN * f[0]) < 1e-12
    m1 = S.Model(c=0.7, N0=1.3, Na=(0.6, 0.9, 0.4), ND=0.5)
    f, W, Y, Z = m1.F(x); assert abs(f[4] + S.K_OPEN * f[0]) > 1e-3


def test_image_sum_periodic_and_symmetric():
    T = 0.3 + 1.1j; P = 0.4 + 0.2j
    Y1 = S.Yfun(P, T)[0]; Y2 = S.Yfun(P + T, T)[0]; Y3 = S.Yfun(T - P, T)[0]
    assert abs(Y1 - Y2) < 1e-10 and abs(Y1 - Y3) < 1e-10
    assert abs(S.Yfun(np.pi / 2 + T / 2, T)[0]) < 1e-10
