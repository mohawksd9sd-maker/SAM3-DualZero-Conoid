"""Doc 80 calculation note (Higgs matching spread source; stau-LSP options). Originator: Shawn Dykes.
Reads committed JSON only."""
import json
import os

D = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc80")


def _j(n):
    return json.load(open(os.path.join(D, n)))


def _runs(d):
    return {(r["tag"], r.get("group", r.get("MW"))): r["res"] for r in d["runs"]}


def test_gY_dominates_the_spread():
    r = _runs(_j("results_spread80.json"))
    for t in ("b2_0.3_-0.6", "r2_0.5_0"):
        full = r[(t, "none")]["Mh"] - r[(t, "all")]["Mh"]
        assert 1.5 < full < 1.9
        assert abs(r[(t, "none")]["Mh"] - r[(t, "lambda")]["Mh"]) < 0.1
        assert abs(r[(t, "none")]["Mh"] - r[(t, "yt")]["Mh"]) < 0.1
        assert r[(t, "none")]["Mh"] - r[(t, "gY")]["Mh"] > 1.2


def test_like_for_like_spread_is_about_half_a_GeV():
    a = _runs(_j("results_spread80_mw.json"))
    b = _runs(_j("results_spread80.json"))
    for t in ("b2_0.3_-0.6", "r2_0.5_0"):
        d = b[(t, "all")]["Mh"] - a[(t, 80.349843)]["Mh"]
        assert 0.3 < d < 0.7
        slope = (a[(t, 80.398)]["Mh"] - a[(t, 80.37)]["Mh"]) / 28.0      # GeV per MeV
        assert 0.04 < slope < 0.08


def test_no_valid_light_charged_free_window_except_narrow_bino():
    d = _j("results_lsp80.json")
    ok = [r for r in d["rows"] if r["ok"] and not any("invalid" in p for p in r["problems"])]
    bino = [r for r in ok if r["lsp"] == "chi1"]
    assert {(r["A0"], r["m0"]) for r in bino} == {(0.0, 0.9), (-0.6, 0.9), (-0.6, 1.0)}
    assert all(r["snutau"] > r["stau1"] for r in ok)
