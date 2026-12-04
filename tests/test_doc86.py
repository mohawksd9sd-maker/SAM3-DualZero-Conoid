"""Doc 86 checks: stau HSCP signature and our own CBBN check (framework: Shawn Dykes)."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc86"); sys.path.insert(0, D)
import cbbn86 as CB   # noqa: E402
C = json.load(open(os.path.join(D, "results_collider86.json")))
B = json.load(open(os.path.join(D, "results_cbbn86.json")))
S = json.load(open(os.path.join(D, "spectra86.json")))
P = {p["tag"]: p for p in C["points"]}
Q = {p["tag"]: p for p in B["points"]}


def test_spectra_rescale_matches_doc84():
    d84 = {p["tag"]: p for p in json.load(open(os.path.join(ROOT, "experiments", "doc84", "results_grav84.json")))["points"]}
    for t, s in S.items():
        m = s["masses"]
        assert abs(m["1000015"] / d84[t]["m_stau"] - 1) < 1e-6
        assert min(abs(v) for k, v in m.items() if int(k) > 1000000 and int(k) != 1000015) > m["1000015"]  # stau NLSP


def test_cross_sections_consistent():
    for t, p in P.items():
        for E in ("13000", "14000"):
            s = p["sigma"][E]
            assert 0.5 < s["LO_MG"] / s["LO_ours"] < 3.1           # independent LO tools agree within PDF/large-x spread
            assert 1.05 < s["K_same"] < 1.3                        # NLO/LO, same PDF
            assert s["band"][0] <= s["best"] * (1 + 1e-9) <= s["band"][1] * (1 + 1e-9)
            assert s["cascade_fraction"] < 0.05 and s["H_resonance_bound"] < 0.1 * s["best"] + 1e-30
    s = P["b2_0.3_-0.6"]["sigma"]["14000"]
    assert 0.010 < s["band"][0] and s["band"][1] < 0.016


def test_limits_and_projection():
    assert all(not p["excluded_now"] for p in C["points"])
    assert 0.1 < P["b2_0.3_-0.6"]["ratio_to_cms_obs"] < 0.25
    hl = P["b2_0.3_-0.6"]["N_selected_HL"]
    assert 10 < hl[0] < hl[2] < 30 and P["b2_0.3_-0.6"]["HL_excludable"]
    assert P["b2_0.3_-0.6"]["N_selected_run3"] < 3
    assert not any(P[t]["HL_excludable"] for t in P if t != "b2_0.3_-0.6")
    assert 1050 < C["reach_HL_excl_GeV"] < 1300


def test_binding_energy_and_point_limit():
    assert abs(CB.binding_energy(1e6, R_fm=1e-6) / CB.point_bohr(1e6) - 1) < 2e-3
    assert 0.34 < CB.binding_energy(1e6) < 0.355                  # MeV, finite 4He size


def test_cbbn_passes_with_margin():
    for t, r in Q.items():
        assert r["cbbn_ok"] and r["li6_conservative"] < 1e-15
        assert 1e3 < r["tau_limit_s_conservative"] < 5e3 and r["tau_max_s"] < 0.25 * r["tau_limit_s_conservative"]
        assert r["S_needed_MeVb_conservative"] > 1e6
        assert 7.5 < r["T_half_keV"] < 9
