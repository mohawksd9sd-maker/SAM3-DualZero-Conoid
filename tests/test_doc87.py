"""Doc 87 checks: stau hadronic BR and our own hadronic BBN (framework: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc87"); sys.path.insert(0, D)
import br87 as BR   # noqa: E402
B = json.load(open(os.path.join(D, "results_br87.json")))
PY = json.load(open(os.path.join(D, "results_pythia87.json")))
J = json.load(open(os.path.join(D, "results_inj87.json")))
P = {p["tag"]: p for p in J["points"]}
D84 = {p["tag"]: p for p in json.load(open(os.path.join(ROOT, "experiments", "doc84", "results_grav84.json")))["points"]}


def test_amplitude_checks():
    assert max(B["checks"]["ward"]) < 1e-8
    assert abs(B["checks"]["C_over_M1_2sqrt2_F"] - 1) < 1e-9
    lo, hi = B["checks"]["steffen_like_1TeV_M1_1p1"]
    assert 1.0e-3 < lo < hi < 2.5e-3


def test_ward_live():
    assert BR.ward_check() < 1e-8


def test_br_values():
    for p in B["points"]:
        b = p["br"]
        assert 1e-3 < b["mG1_eta+1"] < b["mG1_eta-1"] < 6e-3
        assert b["mG1_Qmin1_eta+1"] >= b["mG1_eta+1"]
        heavy = [k for k in b if not k.startswith("mG1_")]
        assert all(abs(b[k] / b["mG1" + k[k.index("_"):]] - 1) < 0.02 for k in heavy)   # BR ~ independent of m_G


def test_pythia_yields():
    qq = sorted(PY["qq"], key=lambda r: r["Q"])
    ns = [r["mult"]["n"] for r in qq]
    assert all(b >= a - 0.02 for a, b in zip(ns, ns[1:]))
    assert 0.4 < [r for r in qq if abs(r["Q"] - 91.19) < 0.1][0]["mult"]["n"] < 0.7
    t = PY["tau"]["436.0"]["mult"]
    assert t["n"] < 1e-3 and 0.4 < t["pi+"] < 0.55


def test_sbbn_and_thresholds():
    s = J["sbbn"]
    assert abs(s["Yp"] - 0.247) < 0.002 and abs(s["DH"] / 2.45e-5 - 1) < 0.03
    assert 4e4 < J["em_threshold_keV_s"][1] < 5e4
    assert J["stopping_over_nuclear"]["0.03"] < 1e-2 < J["stopping_over_nuclear"]["0.01"]
    c1, c100 = J["cascade_1GeV"], J["cascade_100GeV"]
    assert c100[1] < c1[1] and 0.3 < c1[0] < 1.0


def test_doc84_ceilings_pass_and_windows():
    for t, p in P.items():
        for vn, v in p["variants"].items():
            a = v["at_doc84_ceiling"]
            assert abs(a["dDH"]) < 5e-3 and a["dYp"] < 1e-4 and a["res"]["He3H"] / a["res"]["DH"] < 1.0
            c = v["combined"]
            assert c["below_em_onset"] and c["tau_s"] < 1e4
            assert c["mG_ceiling"] >= 0.99 * D84[t]["mG_max_allowed"]          # no window shrinks below doc 84
            assert c["TR_max_DM"] >= 0.99 * D84[t]["TR_max_DM"]
    assert P["b2_0.3_-0.6"]["variants"]["nominal"]["combined"]["set_by"] == "CBBN"
    assert P["r2_0.75_-0.2"]["variants"]["nominal"]["combined"]["set_by"] == "Omega_NTP"
    assert 30 < P["b2_0.3_-0.6"]["variants"]["conservative"]["combined"]["mG_ceiling"] < 40
