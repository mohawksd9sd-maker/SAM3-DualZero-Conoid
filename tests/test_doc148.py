"""Doc 148 tests: the far-region assumption of docs 121-122 (originator: Shawn Dykes)."""
import json, os, sys
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc148")
sys.path.insert(0, D)
import far148 as F  # noqa: E402


def test_criteria_preregistered():
    c = json.load(open(os.path.join(D, "criteria148.json")))
    assert c["doc"] == 148 and c["committed_before_any_doc148_code"]
    assert "negative_wording" in c["rules"] and "citations" in c["rules"]
    for k in ("A_literature", "B1_end_geometry", "B2_translation_mode_rates", "B3_adiabatic_tube_error",
              "C_compact_brane_variant", "D_doc97_ns_literature"):
        assert k in c["tests"]


def test_translation_mode_rates():
    r = F.B2()
    assert r["pass_"]
    h = r["hex"]
    assert abs(h["slope_generic_closed"] + 2) < 0.01      # doc 121's rate -2 off the branes
    assert abs(h["slope_brane_closed"]) < 0.01            # rate 0 along the brane face
    assert h["slope_remainder"] < -1.95                   # remainder after the face translation decays
    assert abs(r["compact_control"]["slope_closed"] + 5) < 0.01


def test_tube_background_rates():
    r = F.B3()
    assert r["pass_"] and abs(r["slope_value_numeric"] + 1) < 0.01 and abs(r["slope_grad_numeric"] + 2) < 0.01


def test_no_compact_sl_in_c3():
    pytest.importorskip("sympy")
    r = F.C1()
    assert r["sympy_exact"] and abs(r["stokes_integral"]) / r["volume"] < 1e-8


def test_saved_results():
    r = json.load(open(os.path.join(D, "results148.json")))
    assert r["B_reading"] == "STEPS_HOLD_ONLY_WITH_MULTI_WEIGHT"
    assert r["B1"]["pass_"] and r["B2"]["pass_"] and r["B3"]["pass_"] and r["C1"]["pass_"]
    assert all(abs(x - 1) < 0.15 for x in r["B1"]["ratios_corrected"])
