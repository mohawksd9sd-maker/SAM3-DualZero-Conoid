"""Doc 90 checks: tan(beta) from m_b with the full resummed Delta_b, Bs->mumu settled, f_2 fixed by Newton's constant
(framework: Shawn Dykes)."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc90")
S = json.load(open(os.path.join(D, "results_sum90.json")))
DB = json.load(open(os.path.join(D, "results_db90.json")))
D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(ROOT, "experiments", "doc83", "results_unif83.json"))) if o["method"] == "full:base"}


def test_chain_reproduces_doc83_and_delta_b_structure():
    for t, c in S["chain"].items():
        assert abs(c["tanb"] - D83[t]["tanb"]) < 0.02
        assert c["Db_qcd"] > 0 > c["Db_hig"] and c["Db_win"] < 0 and 0.08 < c["Delta_b"] < 0.15
        assert 56.0 < c["tanb_noDb"] < 56.6                      # Delta_b moves tan(beta) up by 3.7-5.6 units
        assert c["budget"]["qcd15"] > c["budget"]["mb"] * 10     # 2-loop gluino term dominates over the m_b input


def test_softsusy_hd_condition_lower_tanb_and_gap():
    for t, s in S["softsusy"].items():
        assert 57.5 < s["tanb_MS"] < 59.5 and 1.5 < s["method_gap"] < 3.5
        assert 1.5 < s["sigma_tanb"] < 3.5


def test_bsmumu_settled():
    s = S["softsusy"]
    for t in ("r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0_0"):
        assert not s[t]["excluded_central"] and s[t]["bsmumu_range"][1] < S["limit_bsmumu"]
    e = s["b2_0.8_-0.6"]
    assert e["excluded_central"] and e["bsmumu_range"][0] < S["limit_bsmumu"] < e["bsmumu_range"][1]   # marginal
    p = S["plane"]
    assert p["n_bs_excluded"] < 0.3 * p["n_valid"] and all(m0 >= 0.7 for m0, a0 in p["excluded"])


def test_delta_b_uncertainty_cancels_in_bsmumu():
    sh = {(o["tag"], o["name"]): o for o in json.load(open(os.path.join(D, "results_sshd90.json"))) if "error" not in o}
    b = sh[("r2_0.5_0", "base")]["bsmumu"]
    for n in ("dbqcd+15", "dbqcd-15"):
        assert abs(sh[("r2_0.5_0", n)]["bsmumu"] / b - 1) < 0.01


def test_no_neutral_lsp_relic_and_f2_fixed():
    assert S["relic"]["min_omega_bino"] > 1.0 and S["plane"]["n_bino_lsp"] > 0
    f = S["f2"]
    assert f["delta_derived_max"] < -1e27 and f["scalar_mass_tachyonic_GeV"] > 7.4e15
    assert 1e-31 < f["tuning_needed"] < 1e-28
