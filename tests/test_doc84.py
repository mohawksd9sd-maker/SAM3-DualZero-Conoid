"""Doc 84: gravitino DM vs T_R and stau NLSP checks (framework: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc84")
sys.path.insert(0, D); sys.path.insert(0, os.path.join(ROOT, "experiments", "doc83"))
import grav84 as GV   # noqa: E402

R = json.load(open(os.path.join(D, "results_grav84.json")))


def test_group_factors_and_gstar():
    assert [int(x) for x in GV.c_coeffs()] == [11, 27, 72]
    assert GV.gstar_mssm() == 228.75


def test_omega_conversion_matches_published_ratio():
    w = GV.omega_over_c()
    for wi, ci in zip(GV.OMEGA_PS, (11, 27, 72)):
        assert abs(w / (wi / ci) - 1) < 0.01


def test_goldstino_width():
    a, b = GV.width_goldstino_check()
    assert abs(a / b - 1) < 1e-12


def test_points():
    assert len(R["points"]) == 5
    for p in R["points"]:
        assert p["chi1_over_stau"] > 1.0                      # stau is the NLSP
        assert 1e4 < p["TR_max_DM"] < 3e7 and not p["lepto_ok"]  # gravitino DM needs low T_R
        assert p["tau_at_TR_max"] < GV.TAU_CBBN
        assert 10.0e3 < p["M_S"] < 12.5e3
