"""Doc 82 calculation note: full SMDR inside the unification loop, one pre-declared EW input set.
Originator: Shawn Dykes. Reads committed JSON only."""
import json
import os

D = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc82")
TAGS = ["r2_0.5_0", "r2_0.75_-0.2", "b2_0.3_-0.6", "b2_0.8_-0.6", "b2_0_0"]


def _rows(*names):
    out = {}
    for n in names:
        for o in json.load(open(os.path.join(D, n))):
            if o["res"].get("ok"):
                out[(o["tag"], o["method"])] = o["res"]
    return out


R = _rows("results_unif82_base.json", "results_unif82_mw.json", "results_unif82_qvar.json")


def _phys_ms(tag, method):
    r = R[(tag, method)]
    if method.endswith("@Qhalf"):
        return r["M_S"] / 0.5
    if method.endswith("@Qtwo"):
        return r["M_S"] / 2.0
    return r["M_S_phys"]


def test_all_five_points_for_each_scheme():
    for m in ("full:base", "v4mw:base", "full:mw80.3559", "full:mw80.3692",
              "full:mw80.3825", "full:mw80.384", "full:base@Qhalf", "full:base@Qtwo",
              "v4mw:mw80.3692"):
        assert {t for t, meth in R if meth == m} == set(TAGS)


def test_baseline_full_smdr_window():
    mh = [R[(t, "full:base")]["Mh"] for t in TAGS]
    mt = [R[(t, "full:base")]["Mt"] for t in TAGS]
    ms = [R[(t, "full:base")]["M_S_phys"] / 1e3 for t in TAGS]
    assert 124.08 < min(mh) < 124.15 and 124.99 < max(mh) < 125.03
    assert 171.30 < min(mt) < 171.32 and 171.66 < max(mt) < 171.68
    assert 10.05 < min(ms) < 10.15 and 11.15 < max(ms) < 11.25
    for t in TAGS:
        mw = R[(t, "full:base")]["MW_at_solution"]
        assert 80.342 < mw < 80.347


def test_method_spread_larger_than_doc80_likeforlike():
    for t in TAGS:
        d0 = R[(t, "full:base")]["Mh"] - R[(t, "v4mw:base")]["Mh"]
        d1 = R[(t, "full:mw80.3692")]["Mh"] - R[(t, "v4mw:mw80.3692")]["Mh"]
        assert 0.80 < d0 < 0.92
        assert 0.94 < d1 < 1.02


def test_mw_input_hits_target_and_mh_rises_with_mw():
    for t in TAGS:
        seq = [("full:base", None), ("full:mw80.3559", 80.3559), ("full:mw80.3692", 80.3692),
               ("full:mw80.3825", 80.3825), ("full:mw80.384", 80.384)]
        mhs = []
        for m, tgt in seq:
            r = R[(t, m)]
            mhs.append(r["Mh"])
            if tgt is not None:
                assert abs(r["MW_at_solution"] - tgt) < 2e-4
        assert mhs == sorted(mhs)
        slope = (mhs[-1] - mhs[1]) / ((80.384 - 80.3559) * 1000.0)  # GeV per MeV
        assert 0.04 < slope < 0.08


def test_q_scale_band_and_physical_ms():
    for t in TAGS:
        h, b, w = R[(t, "full:base@Qhalf")], R[(t, "full:base")], R[(t, "full:base@Qtwo")]
        assert h["Mh"] < b["Mh"] < w["Mh"]
        assert 0.3 < b["Mh"] - h["Mh"] < 0.55
        assert 0.3 < w["Mh"] - b["Mh"] < 0.45
        ms0 = b["M_S_phys"]
        assert abs(_phys_ms(t, "full:base@Qhalf") - ms0) / ms0 < 0.03
        assert abs(_phys_ms(t, "full:base@Qtwo") - ms0) / ms0 < 0.04


def test_interpolation_far_below_linear_fit():
    for row in json.load(open(os.path.join(D, "results_interp82.json"))):
        assert abs(row["Mh_from_lambda_grid"] - row["Mh"]) < 1e-6
        for k in ("lambda", "yt", "g2", "gY", "g3"):
            assert abs(row[k]["rel_err_grid"]) < 1e-7
            assert abs(row[k]["rel_err_linear_fit"]) > abs(row[k]["rel_err_grid"])


def test_ew_decision_predates_and_names_gf_baseline():
    text = open(os.path.join(D, "inputs82_DECISION.md")).read()
    assert "BEFORE any M_h" in text
    assert "G_F" in text and "M_W is an output" in text
