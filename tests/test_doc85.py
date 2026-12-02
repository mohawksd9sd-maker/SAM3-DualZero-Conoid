"""Doc 85 checks (framework: Shawn Dykes)."""
import json, os, sys
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc85"); sys.path.insert(0, D)
import bary85 as B   # noqa: E402
R = json.load(open(os.path.join(D, "results85.json")))


def test_sphaleron_and_flat_directions():
    assert B.harvey_turner(3, 1) == Fr(28, 79) and B.harvey_turner(3, 2) == Fr(8, 23)
    assert B.lifting_order("LHu")[0] == 4 and B.lifting_order("udd")[0] == 6 and B.lifting_order("QdL")[0] == 6
    assert B.lifting_order("QQQL")[0] == 4 and B.BL(B.DIRECTIONS["QQQL"]) == 0


def test_ad_yield_closed_form():
    Y, _ = B.Y_AD(4, 1e6, 4e3, 1e20)
    assert abs(Y / (1e20 * 1e6 / (2 * B.MPBAR ** 2)) - 1) < 1e-9


def test_dy_validation_and_points():
    c = R["checks"]
    assert 0.6 < c["sigma_Z_ll_13TeV_LO_nb"] / c["sigma_Z_ll_13TeV_ATLAS_nb"] < 0.85
    P = {p["tag"]: p for p in R["points"]}
    assert P["b2_0.3_-0.6"]["stau"]["N_hl_3000"] > 20 and P["b2_0_0"]["stau"]["N_hl_3000"] < 1
    assert all(p["stau"]["ctau_min_m"] > 1e3 for p in R["points"])
    assert [p["nonthermal_ok"] for p in R["points"]] == [True, True, False, True, False]
    assert all(p["LHu_natural"]["m_nu1_eV"] < 1e-6 for p in R["points"])
