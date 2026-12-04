"""Doc 97 checks: CPT-symmetric universe numbers recomputed (questions: Shawn Dykes)."""
import json, math, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "experiments", "doc97", "results_cpt97.json")))


def test_landau_zener():
    for p, (num, ex) in R["lz"].items():
        assert abs(num - ex) < 1e-5


def test_dm_mass():
    d = R["dm"]
    assert abs(d["M1"] / 4.8e8 - 1) < 0.05                 # reproduces BFT 2018 within 5 %
    assert abs(d["target"] - 4.373e-10) < 2e-12
    assert d["variants"]["in-out vacuum instead of CPT vacuum"] < 0.7 * d["M1"]


def test_neutrinos():
    n = R["nu"]
    assert abs(n["sum_NO"] - 0.0588) < 2e-4 and n["sum_NO"] < n["desi"] < n["sum_IO"]
    assert 1.4 < n["mbb_meV"][0] < 1.6 and 3.6 < n["mbb_meV"][1] < 3.8


def test_dimension_zero_tilt():
    p = R["dimzero"]["points"]
    assert abs(p["M_Pl"]["a3"] - 0.0189) < 0.0005 and abs(p["M_Pl"]["cb"] + 0.0031) < 0.0002     # reproduces Boyle-Turok inputs
    assert abs(p["M_Pl"]["ns"] - 0.958) < 0.001
    assert abs(p["M_Pl"]["ns"] - (1 - 7 * p["M_Pl"]["a3"] / math.pi)) < 1e-12
    pulls = R["dimzero"]["pulls"]
    assert min(v for k, v in pulls.items() if "Planck 2018" not in k) > 3.0                     # >= 3 sigma against every 2025 data set
    assert pulls["M_Pl | P-ACT-LB (ACT DR6 2025)"] > 4.5
    assert p["M_Pl"]["A_with_data_ns"] / 2.10e-9 < 0.4
