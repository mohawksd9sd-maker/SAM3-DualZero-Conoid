"""Doc 143 tests (originator: Shawn Dykes): low-resolution U(2)-invariant cohomogeneity-3 trial continuation of the rate-1
squashing mode. Light checks only: Hitchin-dual calibration, the linear spectrum at Casimir <= 60, the Bryant-Salamon control
and the wrong-sign must-fail control in the sigma-form flow, and the recorded verdict. The shooting runs themselves are too slow
for a test; their results are in experiments/doc143/results143.json."""
import json, os, sys
import numpy as np

_d = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc143")
sys.path.insert(0, _d)


def _flow():
    import basis143 as BB, flow143 as FL
    b = BB.Basis(60, 120, 143)
    return FL, FL.Flow2(b)


def test_hitchin_dual_calibration():
    import flow143 as FL
    assert FL.CAL["hat_minus_IMO"] < 1e-12 and abs(FL.CAL["lambda_cone"] + 4) < 1e-12


def test_spectrum_bs_and_must_fail_C60():
    import run143 as R
    FL, f2 = _flow()
    assert np.abs(f2.F(0.0, f2.Ystar)).max() < 1e-10            # the cone is a fixed point
    sp, off = R.spectrum2(f2, f2.DF())
    assert off < 1e-10
    def has(lbl, rate): return min(abs(x - rate) for x in sp[lbl]["closed_subspace"]) < 1e-5
    assert has("(2, 0)", 1.0) and has("(2, 2)", 2.17891) and has("(4, 0)", 4.0)
    assert not has("(2, 0)", 2.6235) and not has("(2, 2)", 3.0)   # doc 137b's two non-torsion-free modes are absent
    bs = R.bs_control(f2, "DOP853", 1e-11, t1=3.0)
    assert bs["max_rel_err"] < 1e-8
    bad = R.bs_control(FL.Flow2(f2.B, sign=-1.0), "DOP853", 1e-11, t1=3.0)
    assert not (bad["max_rel_err"] < 1e-2)


def test_recorded_verdict():
    r = json.load(open(os.path.join(_d, "results143.json")))
    assert r["verdict"]["pre_registered_label"] in ("RESOLUTION_LIMITED", "UNDETERMINED")
    assert r["verdict"]["angular_test_passed"] is False
