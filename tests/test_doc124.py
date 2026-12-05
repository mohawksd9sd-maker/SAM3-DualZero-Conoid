"""Doc 124 tests: two-brane core reduction and far-field matching (originator: Shawn Dykes)."""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc124"))
import core124 as C  # noqa: E402


def test_criteria():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc124", "criteria124.json")))
    assert c["doc"] == 124 and set(c["outcomes"]) == {"EXISTS", "OBSTRUCTED", "INCONCLUSIVE"}


def test_reduction_cohomogeneity_three():
    r = C.R1()
    assert r["pass_"] and r["cohomogeneity_7d"] == 3 and not r["ODE_reduction"]


def test_far_field_kink_is_three_sixteenths():
    f = C.F1()
    assert f["pass_"] and abs(f["c_float"] - 3 / 16) < 1e-12 and len(f["integration_constants"]) == 2


def test_outcome():
    r = C.run()
    assert r["outcome"] == "INCONCLUSIVE" and not r["significant"]


# --- addendum: probe-level core solve (usage limit lifted) ---
import probe124 as P  # noqa: E402


def test_probe_reduction_exact():
    s = P.symbolic()
    assert s["pass_"] and s["omega0_pullback"] == ["0", "0", "0"]


def test_probe_far_field_and_core():
    n = P.numeric(0.5)                          # kappa = eps q with eps = 1, q = 1/2
    assert n["ode_vs_closed_rel_err"] < 1e-8
    assert abs(n["far_offsets"][-1] - 3 / 16) < 1e-6
    assert n["tangent_angle_deg_at_b"]["1e-6"] > 89.9 and abs(n["tangent_angle_deg_at_b"]["1e6"] - 60) < 1e-3
    assert P.series()["pass_"]


def test_probe_outcome():
    r = P.run()
    assert r["outcome"] == "PROBE_EXISTS" and r["E1_full_core"].startswith("still open")
