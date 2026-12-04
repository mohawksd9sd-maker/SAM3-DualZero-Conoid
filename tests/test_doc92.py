"""Doc 92 checks: cancelling the f2 Lambda^2 scalar soft term (questions: Shawn Dykes)."""
import json, math, os
import numpy as np
from scipy.integrate import quad
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc92")
M = json.load(open(os.path.join(D, "results_mech92.json")))
P = {o["name"]: o for o in json.load(open(os.path.join(D, "results_pt92.json")))}


def test_moment_nogo_gravity_and_scalar_share_f2():
    for r in M["A_moments_S4"].values():
        assert abs(r["curvature_coeff"] - 2) < 5e-3 and abs(r["mass_coeff"] + 1) < 5e-3
        assert abs(r["ratio"] + 0.5) < 2e-3          # f-independent: no cutoff choice separates them
    assert M["B_trPhi2_over_norm"][0] > 0


def test_heat_kernel_spin_data():
    b = M["C_b_per_spin"]
    assert abs(b["complex_scalar"] - 1 / 3) < 1e-9 and abs(b["weyl"] - 2 / 3) < 1e-9 and abs(b["vector"] + 11 / 3) < 1e-9
    gu = M["C_gravity_units"]
    assert abs(gu["weyl"] - 1) < 1e-12 and abs(gu["vector"] + 4) < 1e-12
    assert abs(M["C_S4_a2"]["scalar"] - 2) < 1e-3 and abs(M["C_S4_a2"]["dirac"] + 4) < 1e-3


def test_supertrace_theorem_and_mssm_counts():
    t = M["D_supertrace_toy"]
    assert abs(t["susy_mean"]) < 1e-5 and t["susy_std"] < 1e-5
    assert abs(t["soft_mean"] - t["soft_expected"]) < 1e-5 and t["soft_std"] < 1e-5
    assert t["trQ2_std"] > 0.1 and abs(t["trQ2_ratio"] - 1) < 1e-5
    m = M["D_MSSM"]
    assert m["Nchi"] == 49 and m["NV"] == 12 and abs(m["TrY"]) < 1e-12
    assert [round(x, 6) for x in m["b_full"]] == [6.6, 1.0, -3.0]      # mixed signs: full supertrace fails
    assert len(set(round(x, 6) for x in m["b_chiral_only"])) == 3       # non-unified


def test_split_cutoff_and_dual_zero():
    fB = lambda u: (2 * u - 0.5 * u * u) * np.exp(-u)
    assert fB(0.0) == 0
    assert abs(quad(fB, 0, 80)[0] - 1) < 1e-9 and abs(quad(lambda u: u * fB(u), 0, 80)[0] - 1) < 1e-9
    soph = quad(lambda x: x ** x, 0, 1)[0]
    assert abs(M["F_dualzero"]["sum_eps"] + 0.927 * soph) < 1e-9 and M["F_dualzero"]["sum_eps"] != 0


def test_delta0_point():
    b = P["base"]
    assert abs(b["hd_check"]) < 1e-3 and 58.5 < b["tanb_MZ"] < 60.5
    assert b["lsp"] == "chi1" and 3400 < b["chi1"] < 3600 and 3500 < b["stau1"] < 3900
    assert b["relic_omega_full"] > 1                                   # thermal bino overcloses: needs the doc 89 gravitino
    assert 3.85e-9 < b["bsmumu_norm"] < 3.95e-9                         # ~2 sigma above the measurement
    assert {P[k]["lsp"] for k in ("dbqcd+15", "dtau2", "A1.5")} == {"stau1"}   # LSP identity not robust
    assert not P["s+1"].get("bad") and "error" not in P["s+1"]          # doc 88's s=+1 exclusion does not survive
