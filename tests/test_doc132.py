"""Doc 132 tests (originator: Shawn Dykes): strong dynamics of the leftover SU(2) at a = 0."""
import importlib.util, os
import numpy as np

_p = os.path.join(os.path.dirname(__file__), "..", "experiments", "doc132", "strong132.py")
_spec = importlib.util.spec_from_file_location("strong132", _p)
s = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s)


def test_matching_R_charge_and_quartic():
    r = s.S1()
    assert r["pass_"] and r["b0_2adj"] == 2 and r["R_anomaly"] == 0.5


def test_no_invariant_superpotential_on_coulomb_branch():
    E, F, H = s.sl2_on_polys(4)
    assert s.invariants_dim([E, F, H]) == 0
    assert s.invariants_dim(list(s.sl2_on_polys(0))) == 1


def test_dorey_validation_and_one_mass_zero():
    r = s.S3()
    assert r["pass_"] and r["n_allmass_vacua"] == 3 and r["W_onemass_max"] == 0.0


def test_so4_split_and_three_zero_record():
    assert s.S5()["pass_"]
    r6 = s.S6()
    assert r6["pass_"] and r6["weyl_fixed_points_x"]["w1"] == [-1.0, 0.0]
