"""Doc 96 checks: twistor light-first framework and the three-zeros map (questions/motivation: Shawn Dykes)."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "experiments", "doc96", "results_twistor96.json")))


def test_three_regions():
    r = R["T1"]["regions"]
    assert max(abs(r["real x"]["min"]), abs(r["real x"]["max"])) < 1e-12          # real points: whole line in PN
    assert r["Im x future timelike"]["frac_neg"] == 1.0 and r["Im x past timelike"]["frac_pos"] == 1.0
    assert 0.2 < r["Im x spacelike"]["frac_pos"] < 0.8
    a, b = R["T1"]["identity"]; assert abs(a - b) < 1e-10
    e = sorted(R["T1b"]["eig"]); assert e[0] < 0 < e[1] and max(R["T1b"]["crossings"]) <= 2


def test_incidence_and_penrose():
    assert R["T2"]["det_null"] < 1e-12 and abs(R["T2"]["det_time"] - R["T2"]["interval"] / 2) < 1e-9
    assert R["T3"]["box"] < 1e-5 * R["T3"]["scale"] and R["T3"]["box_phi2"] > 1e3 * R["T3"]["box"]


def test_helicity_mass_infinity():
    for k, (re, im) in R["T4"].items():
        assert abs(complex(re, im)) > 0
    assert abs(R["T5"]["m2"] - R["T5"]["I12sq"]) < 1e-10
    d = R["T5"]["dets"]; assert d["0.0"] == 0 and abs(d["1.0"] - d["-1.0"]) < 1e-15 and abs(d["3.0"] - 0.25) < 1e-12
    assert R["T5"]["ranks"] == {"0.0": 2, "1.0": 4, "-1.0": 4}


def test_three_point_distance():
    assert abs(R["T6"]["d_sampled"] - R["T6"]["d_exact"]) < 1e-3 and R["T6"]["d_sampled"] <= R["T6"]["d_exact"] + 1e-12
