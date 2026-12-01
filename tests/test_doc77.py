"""Docs 77-79 (SMDR rerun / two-loop m_A / stau mixing / hadronic BBN; BH log from Dual-Zero alone; Yang-Mills gap check).
SAM-3 / Dual-Zero originator: Shawn Dykes.  Needs no SOFTSUSY binary and no Monte Carlo rerun: checks formulas,
small exact computations and the committed result files."""
import json
import os
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "experiments", "doc77")
sys.path.insert(0, D)
sys.path.insert(0, os.path.join(D, "bh_log"))
sys.path.insert(0, os.path.join(D, "ym"))


def _j(*p):
    return json.load(open(os.path.join(D, *p)))


def test_stau_mixing_never_fixes_lsp():
    for r in _j("results_ss77.json"):
        m = r["stau_tree_matrix"]
        assert m["m1"] <= m["m_noMix"] + 1e-9          # level repulsion only lowers stau_1
        assert r["ewsb2"]["stau1"] < r["ewsb2"]["chi1"]  # still the lightest MSSM sparticle


def test_two_loop_mA_shift_small():
    for r in _j("results_ss77.json"):
        s = (r["ewsb2"]["mA2"] / r["ewsb1"]["mA2"]) ** 0.5 - 1
        assert 0.0 < s < 0.05
    for t, d in _j("results_rerun77.json").items():
        assert abs(d["v4_ewsb2"]["res"]["Mh"] - d["v4_ewsb1"]["res"]["Mh"]) < 0.05


def test_smdr_within_1sigma_and_scheme_gap():
    for t, d in _j("results_rerun77.json").items():
        s, v = d["smdr_ewsb2"]["res"], d["v4_ewsb2"]["res"]
        assert abs(s["pull_Mt"]) < 1 and abs(s["pull_Mh"]) < 1
        assert 1.5 < v["Mh"] - s["Mh"] < 1.8
        assert 0.5 < s["M_S"] / v["M_S"] < 0.7


def test_bbn_reading():
    import bbn77 as B
    assert B.br_had(1000.0) < B.br_had(5000.0) < 1e-2
    assert B.bound(B.UU_1TEV, 30.0) > 100 * B.bound(B.UU_1TEV, 300.0)  # the hadronic cliff near 60 s
    v = {r["tag"]: r for r in _j("results_bbn77.json")}
    assert all(c["verdict_had"] == ["pass", "pass"] for t in ("r2_0.5_0", "r2_0.75_-0.2", "b2_0.8_-0.6", "b2_0_0")
               for c in v[t]["cases"] if c["mG"] == "benchmark")
    assert 10 < v["b2_0.3_-0.6"]["mG_max_hadBBN_worst"] < 25


def test_bh_log_regulator_universality():
    import bh_log_dz as H
    a = H.part_A()
    for k, r in a.items():
        if "IR shifted" in k:
            assert abs(r["ratio_to_29_90"] - (1 + abs(H.epsilon(2)))) < 1e-4
        else:
            assert abs(r["ratio_to_29_90"] - 1) < 1e-3
    b = H.part_B()
    assert (b["per ln A: S_mixed"], b["S_mc"], b["S_singlet"]) == ("106/45", "167/90", "77/90")


def test_hamiltonian_dz_ladder_decouples():
    import hamiltonian_plaquette as HP
    rel = []
    for g2 in (0.25, 0.1, 0.05):
        d0, _ = HP.gap(g2, 60)
        dl, _ = HP.gap(g2, 60, "ladder")
        rel.append(abs(dl - d0) / d0)
    assert rel[0] > rel[1] > rel[2] and rel[2] < 1e-4


def test_su2_lattice_small_sanity():
    from su2lat import Lattice
    lat = Lattice(4, 4, 2.3, 0.0, seed=3)
    for _ in range(15):
        lat.update(n_or=1)
    assert 0.55 < lat.avg_plaq() < 0.65                 # SU(2) Wilson <P> ~ 0.60 at beta = 2.3
    assert np.allclose(np.linalg.norm(lat.U, axis=-1), 1.0)
