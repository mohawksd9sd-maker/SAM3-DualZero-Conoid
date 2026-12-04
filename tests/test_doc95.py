"""Doc 95 checks: avenue scout, spectral seesaw (n = 1), 'no true nothing' postulate (questions/motivation: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc95")
N = json.load(open(os.path.join(D, "results_nu95.json")))
P = json.load(open(os.path.join(D, "results_vac95.json")))


def test_couplings_at_lambda():
    c = N["couplings_Lambda"]
    assert 0.66 < c["g"][1] < 0.69 and abs(c["g"][0] - c["g"][1]) < 0.01 and abs(c["g"][2] - c["g"][1]) < 0.01   # near-unification at Lambda
    assert abs(c["yt_over_g2"] / math.sqrt(5 / 9) - 1) < 0.10       # one-loop run vs spectral boundary: within 10 %


def test_seesaw_scale():
    assert abs(N["MR3"] / 1.554e14 - 1) < 0.01 and 40 < N["Lambda_over_MR3"] < 55
    assert 1.2e14 < N["MR3_spec"] < 1.45e14
    sys.path.insert(0, D)
    import nu95
    m, _ = nu95.masses("NO", N["m1max_DESI"]); assert abs(m.sum() - 0.0642) < 1e-4
    m, _ = nu95.masses("IO", 0.0); assert m.sum() > 0.0642                    # IO excluded by DESI DR2 (generic)
    # seesaw formula closes
    tb = N["inputs"]["tanb"]; sb = tb / math.sqrt(1 + tb * tb)
    m3 = N["yn_MR"] ** 2 * (174.10 * sb) ** 2 * N["eta"] / N["MR3"] * 1e9
    assert abs(m3 - math.sqrt(2.513e-3)) < 1e-6


def test_cutoff_bound_and_window():
    s = N["scan"]
    assert 5e-5 < s["VL=1_NO"]["mlight_min"] < 2e-4 and 5e-5 < s["VL=CKM_NO"]["mlight_min"] < 2e-4
    assert s["VL=1_NO"]["rows"][0]["minM3"] > N["inputs"].get("LAM", 7.428191e15)
    w = N["window"]["VL=CKM"]
    assert w["mbb_meV"][1] < 7 and w["M1"][1] < 1e8                           # below next-generation 0vbb reach; light N1
    assert max(N["window"][b]["br_mueg"][2] for b in N["window"]) < 1.5e-13 * 1e-4   # >= 4 orders below MEG II


def test_vacuum_term():
    p = P["P1"]
    assert 2.5e-47 < p["rho_obs"] < 2.8e-47 and 110 < p["log10_mismatch"] < 111.5
    r = p["routes"]
    assert r["route 3 supertrace, n_F = n_B (SUSY)"] == 0 and r["route 4, m(s)=s: f4(n_F - 2 n_B), n_B = n_F"] < 0 < r["standard (m=1, bosons not in D)"]


def test_min_length_and_inversion():
    assert P["P2"]["counts"] == [0, 8, 40] and abs(P["P2"]["a_min_m"] - 5.31e-32) < 1e-34
    assert P["P2"]["LIV_ratio"] > 1e4
    p3 = P["P3"]; assert abs(p3["M1"] - p3["Mm1"]) < 1e-8 and abs(p3["M2"] - p3["Mm2"]) < 1e-8 and p3["f0"] == 0


def test_parity_and_quintessence():
    assert P["P4"]["tr_plain"] < 1e-12 and abs(P["P4"]["tr_g5"] - 4) < 1e-12
    q = P["P5"]
    assert abs(q["w0"] + 0.752) < 1e-3 and -0.5 < q["wa_cpl"] < -0.2 and 0.35 < q["dphi"] < 0.5
    assert abs(q["g_needed"] * 2.435e18 - 2 * math.radians(0.277) / q["dphi"]) < 1e-9
    assert q["zeta_max"] < 1e-7 and abs(q["cassini_alpha"] - 3.39e-3) < 1e-4
