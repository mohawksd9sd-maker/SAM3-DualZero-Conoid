"""Doc 118 tests: multi-route attack on the three-cone shape (routes118.py, links118.py, quot118.py, harmG.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc118")
subprocess.run([sys.executable, os.path.join(D, "routes118.py")], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_routes118.json")))
def test_three_nk_links_validate():
    for k in ("F3", "CP3", "S3S3"):
        nk = R["A"][k]["nk"]
        assert nk["dIm_plus_2om2"] < 1e-10 and abs(nk["ReO_norm2"] - 4) < 1e-9 and abs(nk["ReO_ImO_over_vol"] - 4) < 1e-9
    assert (R["A"]["F3"]["b2"], R["A"]["F3"]["b3"]) == (2, 0)
    assert (R["A"]["CP3"]["b2"], R["A"]["CP3"]["b3"]) == (1, 0)
    assert (R["A"]["S3S3"]["b2"], R["A"]["S3S3"]["b3"]) == (0, 2)
def test_goodness_matches_KL_prop_6_3():
    assert R["A"]["F3"]["gamma_mu12_complexdim"] == 8
    for k in ("CP3", "S3S3"):
        assert R["A"][k]["gamma_mu12_complexdim"] == 0 and R["A"][k]["gamma_mu_in_0_12"] == 0
    assert all(w[4] == 0 for w in R["A"]["CP3"]["window"]) and all(w[4] == 0 for w in R["A"]["S3S3"]["window"])
def test_route1_quotients():
    f = R["B"]["fixed_point_min_dist"]
    assert f["R_c"] > 1 and f["L_h1 R_c"] > 1
    for k in ("L_T3 R_c", "L_T3 (Heisenberg elt)", "L_Pc (Heisenberg elt)", "R_s sigma", "L_h R_s sigma (h hbar=1)"): assert f[k] < 1e-8
    q = R["B"]["quotients"]
    assert q["Gamma0 = <R_c>"] == dict(NK=8, gauge=0, H2_flux=0, b2=0, scaling=1)
    assert q["Gamma1 = <L_h1 R_c>"] == dict(NK=4, gauge=4, H2_flux=0, b2=0, scaling=1)
def test_flux_lattice_characters():
    c = R["C"]["S3S3_H3_character"]
    assert abs(c["e"] - 2) < 1e-9 and abs(c["(01)"]) < 1e-9 and abs(c["(012)"] + 1) < 1e-9
    assert abs(R["C"]["F3_H2_Rc_trace"] + 1) < 1e-9
def test_toy_d6_configuration():
    d = R["D"]["example"]
    assert d["I"] == [-3, 3, 3] and d["triple_points"] == 3 and d["susy_resid"] < 1e-12 and R["D"]["z3_translation"]
def test_verdict():
    v = R["verdict"]
    assert v["no_link_has_all_three"] and not v["free_heisenberg_quotient"] and v["min_NK_on_free_quotient"] == 4 and not v["significant"]
