"""Doc 140 (door four): light-first twistor structure and an infinitesimal reading on the Atiyah-Witten cone.
Originator: Shawn Dykes."""
import os, sys, json, math
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
D140 = os.path.join(HERE, "..", "experiments", "doc140")
sys.path.insert(0, D140)
RES = json.load(open(os.path.join(D140, "results140.json")))


def test_criteria_registered_and_results_reference_it():
    crit = json.load(open(os.path.join(D140, "criteria140.json")))
    assert crit["originator"] == "Shawn Dykes" and RES["criteria_commit"] == "be5fa72"
    assert set(crit["questions"]) == {"A_structure", "B_numbers", "C_hyperreal"}


def test_three_zeros_twistor_norm_algebra():
    import light140 as L
    rng = np.random.default_rng(7)
    assert np.abs(L.OM.T @ L.K @ L.OM + L.K).max() < 1e-14            # j flips Sigma
    for _ in range(20):
        Z = rng.normal(size=4) + 1j * rng.normal(size=4)
        F = L.fiber_basis(Z); ev = np.linalg.eigvalsh(F.conj().T @ L.K @ F); xc, xa = L.s4_point(Z)
        assert abs(ev[1] - math.sqrt(xc @ xc)) < 1e-12 and abs(ev[0] + ev[1]) < 1e-12   # fiber spread s = |x_par|
        Zb = np.concatenate([Z[:2], [0, 0]])
        assert abs(L.sigma(Zb) - 1) < 1e-14 and abs(L.sigma(L.jmap(Zb)) + 1) < 1e-14       # brane links at Sigma = +-1, j-related


def test_positive_control_and_two_way_metric():
    import light140 as L
    h = np.zeros((7, 7)); h[0, 0] = 0.4; h[1:, 1:] = -0.3 * L.PV6 + 0.05 * L.PH6
    eta = L.i_phi(h); hh, v = L.h_of(eta)
    assert np.abs(hh - h).max() < 1e-12 and np.abs(L.h_way2(eta) / 2 - h).max() < 1e-8
    assert abs(L.fractions(L.blocks(hh)[0])["Q"] - 1) < 1e-12


def test_rate1_squash_content_is_two_sevenths():
    fr = RES["partA"]["A2"]["rate1"]["way1_schur"]
    assert abs(fr["Q"] - 2 / 7) < 1e-9 and abs(fr["VH"] - 10 / 21) < 1e-9 and abs(fr["HH_0"] - 5 / 21) < 1e-9
    assert abs(fr["VV_tr"] - 4 / 21) < 1e-9 and fr["rr"] < 1e-12 and fr["VV_0"] < 1e-12


def test_verdicts_as_registered():
    vA, vB, vC = RES["verdict_A"], RES["verdict_B"], RES["verdict_C"]
    assert vA["singles_out"] == "NOT_FOUND_WITHIN_FRAMEWORK"        # rate-4 mode has larger Q than rate-1
    assert vA["Q_comparison"]["rate4"] > vA["Q_rate1"]
    assert vA["three_zeros_distinguished"].startswith("YES, but forced")
    assert vB["outcome"] == "NOT_FOUND_WITHIN_FRAMEWORK" and not vB["fourth_point"]["exact_match"]
    assert vC["outcome"] == "CLEAN_RESTATEMENT" and vC["predicts"] is False
    assert vC["residue_rel_diff"] < 1e-12 and vC["laurent_rel_diff"] < 1e-12 and vC["detuned_richardson_rel_diff"] < 1e-8


def test_conjugation_keeps_sign_of_t():
    b2 = RES["partA"]["B2"]
    assert abs(b2["conj_phi_sign"] + 1) < 1e-12 and b2["sign_of_t_is_convention"] is False
