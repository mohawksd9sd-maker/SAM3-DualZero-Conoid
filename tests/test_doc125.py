"""Doc 125 tests: the fourth distinguished point (three-zero picture: Shawn Dykes)."""
import json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "experiments", "doc125"))
import fourth125 as F  # noqa: E402


def test_criteria():
    c = json.load(open(os.path.join(ROOT, "experiments", "doc125", "criteria125.json")))
    assert c["doc"] == 125 and "PINS" in c["definitions"]


def test_mirror_point_harmonic_for_every_beta():
    for b in np.linspace(0.1, 1.4, 14):
        assert abs(F.F1(b) + 1) < 1e-12
    assert abs(F.jinv(-1.0) - 1728) < 1e-9


def test_z3_points_equianharmonic_for_every_beta():
    for b in np.linspace(0.1, 1.4, 14):
        v = sorted(F.F2(b), key=lambda z: z.imag)
        assert abs(v[0] - np.conj(F.E3)) < 1e-9 and abs(v[1] - F.E3) < 1e-9
    assert abs(F.jinv(F.E3)) < 1e-9


def test_cy_branch_point_reencodes_special_lagrangian():
    for b in np.linspace(0.1, 1.4, 14):
        assert abs(F.F3(b) + np.exp(-2j * b)) < 1e-12
    assert F.special(F.F3(np.pi / 3)) == "e^{i pi/3}"
    assert abs(F.jinv(F.F3(np.pi / 4))) > 1


def test_verdict():
    r = F.run()
    v = r["verdict"]
    assert v["all_checks_pass"] and v["fourth_point_exists"]
    assert not v["pins_anything_new"] and not v["a_over_eps_pinned"] and not v["significant"]
