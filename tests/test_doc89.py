"""Doc 89 checks: LSP alternatives and the gravitino mass (framework: Shawn Dykes)."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = json.load(open(os.path.join(ROOT, "experiments", "doc89", "results_grav89.json")))


def test_gaugino_mediation_estimate_inside_windows():
    for t, p in G["points"].items():
        assert 12 < p["m32_gaugino_med"] < 17 and p["inside_window"]
        assert p["tau_s"] < 1.5e3


def test_stable_stau_would_be_excluded():
    assert min(p["omega_stau_if_stable"] for p in G["points"].values()) > 0.01   # any stable charged relic at this level is excluded


def test_no_neutral_lsp_with_right_relic():
    s = G["scan"]
    assert s["min_snutau_minus_stau"] > 1000 and s["min_mu_minus_M1"] > 1000
    assert G["spectral_line"]["min_omega_bino"] > 1.0


def test_gauge_mediation_needs_messenger_below_lambda():
    assert all(p["gmsb_Mmess_over_Lambda"] < 0.1 for p in G["points"].values())
