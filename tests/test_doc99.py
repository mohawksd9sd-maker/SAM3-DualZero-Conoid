"""Doc 99 tests: octonions, triality, J3(O) (oct99.py)."""
import json, os, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "experiments", "doc99")
subprocess.run([sys.executable, os.path.join(D, "oct99.py")], check=True, stdout=subprocess.DEVNULL)
R = json.load(open(os.path.join(D, "results_oct99.json")))
def test_triality_structure():
    a = R["1_2"]
    assert a["resid"] < 1e-10 and a["homo"] < 1e-10
    assert (a["dimG2"], a["dimSU3"], a["dimCOM"], a["comm_in_G2"]) == (14, 8, 2, 0)
def test_no_identical_charges_on_three():
    a = R["1_2"]
    assert a["rel_mismatch"] > 0.3
    assert a["BL"]["v"] == a["BL"]["s"] and a["BL"]["c"] != a["BL"]["v"]
def test_dubois_violette_todorov():
    j = R["3"]
    assert (j["dimF4"], j["dimSpin9"], j["dimSU33"], j["dimSM"], j["derived"], j["centre"]) == (52, 36, 16, 12, 11, 1)
    assert sorted(set(abs(x) for x in j["Y"]["x2+x3"]["charges"])) == [1.0, 3.0]
    assert sorted(set(abs(x) for x in j["Y"]["x1 (2,3)"]["charges"])) == [0.0, 2.0]
def test_sedenion_and_masses():
    assert R["4"]["dimDerS"] == 14
    s3 = R["5"]["S3"]; assert abs(s3[0] - s3[1]) < 1e-12
    assert max(abs(a - b) for a, b in zip(R["5"]["Z3"], R["5"]["brannen"])) < 1e-9
def test_singh_numbers():
    s = R["6"]
    assert s["cayley"] < 1e-9
    assert abs(s["singh_roots"][0] - (2 / 3 - (3 / 8) ** 0.5)) < 1e-9
    assert abs(s["alpha_inv"] - 137.04006) < 1e-4
    assert abs(s["singh"]["mmu/me"]["pull_pole"]) > 1e3 and abs(s["singh"]["mtau/mmu"]["pull_pole"]) > 100
    assert abs(s["singh"]["mt/mc"]["pull"]) > 10
