"""Doc 133 tests (originator: Shawn Dykes): N=1* on T7/S3 and Dorey's x = -1."""
import importlib.util, os, math
import numpy as np

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc133", "nstar133.py")
_spec = importlib.util.spec_from_file_location("nstar133", _p)
n = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(n)


def test_triangle_in_every_torus():
    r = n.N1()
    assert r["pass_"] and all(abs(a - r["formula_3sqrt3_a2"]) < 1e-12 for a in r["areas"])


def test_gauge_coupling_is_T0_and_knob_period_is_T1():
    r = n.N3()
    assert r["pass_"] and abs(r["fixed_T3_calibration"]["ReOmega"]) == 1.0


def test_weyl_is_mirror_and_condensate_differences():
    assert n.N4()["pass_"]
    r6 = n.N6()
    assert r6["pass_"] and min(r6["diffs"]) > 1e-6


def test_higgs_vev_scaling_and_runaway():
    m = np.array([0.7, 1.1, 0.5])
    eig = [e for e in n.higgs_eig(m, 30) if e > 1e-4]
    assert eig and abs(np.median(eig) - math.sqrt(m[1] * m[2])) < 1e-5
    assert n.N7()["pass_"]
