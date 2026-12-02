"""Doc 81 calculation note: bino-window relic density (micrOMEGAs on our SOFTSUSY spectra), own stau yield,
small external-input checks.  Originator: Shawn Dykes.  Reads committed JSON only."""
import json
import os

D = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc81")


def _j(n):
    return json.load(open(os.path.join(D, n)))


def test_window_points_overclose():
    rows = [r for r in _j("results_relic81.json")["rows"] if r["lsp"] == "~o1"]
    assert len(rows) == 3
    for r in rows:
        assert r["bino_fraction_Zn11"] > 0.999
        assert r["omega_full"] > 30 * 0.12
        assert r["omega_full"] <= r["omega_no_coann"] * 1.001


def test_whole_bino_window_overcloses():
    rows = _j("results_scan81.json")["rows"] + _j("results_scan81_fine.json")["rows"]
    bino = [r for r in rows if r.get("lsp") == "~o1"]
    assert len(bino) >= 8
    assert min(r["omega_full"] for r in bino) > 100 * 0.12


def test_own_stau_yield_below_cited_range_top():
    k = [r["kappa_ours"] for r in _j("results_bbn81.json")]
    assert len(k) == 5 and 0.1 < min(k) and max(k) < 0.5


def test_checks():
    c = _j("results_checks81.json")
    assert all(abs(r["ratio_doc76_over_goldstino"] - 1) < 2e-3 for r in c["a_width_goldstino_limit"])
    mp = c["b_matter_parity"]
    assert mp["Hu Q U"] == mp["Hd L E"] == 1 and mp["L L E"] == mp["L Q D"] == mp["U D D"] == -1
    r = c["c_r_reference"]
    assert abs(r["poisson"] - 0.386) < 0.01 and abs(r["goe"] - 0.531) < 0.01 and abs(r["gue"] - 0.600) < 0.01
    assert max(c["d_sommerfeld_estimate"].values()) < 2
