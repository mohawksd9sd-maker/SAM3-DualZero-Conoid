"""Doc 117 tests: hardening the neutrino predictions (nu117.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc117")
subprocess.run([sys.executable, os.path.join(D, "nu117.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_nu117.json")))
BASE = "NuFIT6.0 NO IC24+SK"
def test_sampler_reproduces_published_ranges():
    assert R["1"]["max_rel_dev"] < 2e-3
    s = R["1"]["chk"]["d3"]; assert abs(s["sampled"][0] - 2.451e-3) < 1e-5 and abs(s["sampled"][4] - 2.578e-3) < 1e-5
def test_only_two_koide_branches_exist():
    t = R["2"]["table"]
    assert [k for k, v in t.items() if v] == ["NO (-++)", "IO (++-)"]
    assert all(len(v) <= 1 for v in t.values()) and R["2"]["Q0_NO_ppp"] < 2 / 3
def test_central_values_match_doc112():
    c = R["3c"]
    assert abs(c["m1"] * 1e3 - 0.364) < 0.001 and abs(c["m"][1] * 1e3 - 8.66) < 0.01 and abs(c["m"][2] * 1e3 - 50.13) < 0.01
    assert abs(c["sum"] - 0.0592) < 5e-5 and abs(c["mbeta"] * 1e3 - 8.85) < 0.01
    assert abs(c["mbb"][0] * 1e3 - 1.25) < 0.01 and abs(c["mbb"][1] * 1e3 - 3.97) < 0.01
def test_bands():
    b = R["3"][BASE]
    assert 0.33 < b["m1_meV"]["m3s"] < b["m1_meV"]["med"] < b["m1_meV"]["p3s"] < 0.40
    assert 0.0583 < b["sum_eV"]["m3s"] < 0.0592 < b["sum_eV"]["p3s"] < 0.0600
    assert 8.4 < b["mbeta_meV"]["m3s"] and b["mbeta_meV"]["p3s"] < 9.3
    x = R["3b"]; assert x["mbb_min_meV"][0] > 0.7 and x["mbb_max_meV"][1] < 4.6 and x["sum_eV"][1] < 0.0602
def test_alternative_inputs_agree():
    for nm, b in R["3"].items():
        assert 0.35 < b["m1_meV"]["med"] < 0.37 and 0.0590 < b["sum_eV"]["med"] < 0.0595, nm
def test_koide_adds_nothing_testable():
    d = R["3d"]["diff"]
    assert 0.3 < d["dSum_meV"] < 0.45 and abs(d["dmbeta_meV"]) < 0.01
    assert R["5"]["sep_Euclid_sigmas"] < 0.05
    f = R["3e"]["funnel"]; assert f[0] * 1e3 > 2 and f[1] * 1e3 < 7 and R["3c"]["m1"] < f[0]
def test_inverted_ordering_branch():
    io = R["4c"]
    assert abs(io["sum_eV"]["med"] - 0.102) < 0.001 and io["mbb_min_meV"]["m3s"] > 10
    s = R["4b"]["surv"]["IO (++-)"][0]
    assert not s["DESI DR2 BAO+CMB (LCDM) 95%"] and s["DESI+CMB (w0wa) 95%"]
def test_bounds_and_reach():
    b = R["5"]
    assert b["mbeta_ratio_KATRIN"] > 40 and b["mbeta_ratio_P8"] > 4
    assert min(b["mbb_ratio_KLZ"]) > 6 and min(b["L1000_ratio"]) > 2
    assert b["Sum_minus_DESI"] < 0 < b["Sum_minus_SPA"]
def test_free_choices_and_verdict():
    f, v = R["6"], R["7"]
    assert f["discrete_total"] == 8 and f["n_solutions"] == 2 and f["survivors"] == ["NO (-++)"] and f["continuous_free_parameters"] == 0
    assert not v["significant"] and not v["new_sharp_prediction"] and v["koide_borrowed"]
