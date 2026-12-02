"""Doc 82: full SMDR v1.3 calc_fit evaluated on an (M_t, M_h) grid at Q = M_t, for the baseline
(G_F, M_Z, alpha) scheme and for M_W-as-input variants (G_F' re-solved per grid point so that
SMDR's M_W(PDG) equals the target).  Output: grid82_<scheme>.json.  Framework/questions: Shawn Dykes.
Usage: python grid82.py base | mw80.3692 | ...   (runs in parallel, ~10 s per calc_fit)"""
import json, os, re, subprocess, sys, tempfile
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
SM = os.path.join(HERE, "..", "open_routes_72", "smdr", "SMDR-1.3")
REF = open(os.path.join(SM, "ReferenceModel.dat")).read()
MT = [168.0 + 0.5 * i for i in range(17)]          # 168 .. 176
MH = [122.0, 124.0, 126.0, 128.0]
KEYS = dict(g3="SMDR_g3_in", g2="SMDR_g_in", gY="SMDR_gp_in", yt="SMDR_yt_in", yb="SMDR_yb_in", ytau="SMDR_ytau_in",
            **{"lambda": "SMDR_lambda_in"}, v="SMDR_v_in", MW="SMDR_MW_PDG", MWpole="SMDR_MW_pole", GF="SMDR_GFermi")


def fit(Mt, Mh, GF=None):
    txt = re.sub(r"SMDR_Mt_pole = [^;]*;", "SMDR_Mt_pole = %.6f;" % Mt, REF)
    txt = re.sub(r"SMDR_Mh_pole = [^;]*;", "SMDR_Mh_pole = %.6f;" % Mh, txt)
    if GF is not None:
        txt = re.sub(r"SMDR_GFermi = [^;]*;", "SMDR_GFermi = %.12e;" % GF, txt)
    d = tempfile.mkdtemp(prefix="", dir="/tmp/s82")   # SMDR truncates long file names: keep paths short
    fi, fo = os.path.join(d, "in.dat"), os.path.join(d, "out.dat")
    open(fi, "w").write(txt)
    for tol in ("1e-9", "1e-8", "1e-7"):
        p = subprocess.run(["./calc_fit", "-i", fi, "-o", fo, "-e", tol], cwd=SM, capture_output=True, text=True, timeout=900)
        if os.path.exists(fo):
            break
    if not os.path.exists(fo):
        raise RuntimeError("calc_fit failed at Mt=%s Mh=%s GF=%s: %s %s" % (Mt, Mh, GF, p.stdout[-400:], p.stderr[-400:]))
    out = open(fo).read()
    r = {k: float(re.search(re.escape(v) + r"\s*=\s*([^;]+);", out).group(1)) for k, v in KEYS.items() if k != "GF"}
    r["GF"] = GF if GF is not None else float(re.search(r"SMDR_GFermi = ([^;]+);", REF).group(1))
    r["Mt"], r["Mh"] = Mt, Mh
    for f in (fi, fo):
        os.remove(f)
    os.rmdir(d)
    return r


def point(a):
    Mt, Mh, mw = a
    r0 = fit(Mt, Mh)
    if mw is None:
        return r0
    # M_W input: G_F' from two secant steps (M_W is very nearly linear in G_F)
    slope = -0.5 * r0["MW"] * (1 - (r0["MW"] / 91.1876) ** 2) / (r0["GF"] * (1 - 2 * (r0["MW"] / 91.1876) ** 2))   # tree-level start
    GF1 = r0["GF"] + (mw - r0["MW"]) / slope
    r1 = fit(Mt, Mh, GF1)
    s = (r1["MW"] - r0["MW"]) / (GF1 - r0["GF"])
    GF2 = GF1 + (mw - r1["MW"]) / s
    r2 = fit(Mt, Mh, GF2)
    r2["MW_target"] = mw
    return r2


if __name__ == "__main__":
    scheme = sys.argv[1]
    mw = None if scheme == "base" else float(scheme[2:])
    jobs = [(t, h, mw) for t in MT for h in MH]
    with Pool(8) as p:
        rows = p.map(point, jobs)
    if mw is not None:
        print("max |MW - target| = %.2e GeV" % max(abs(r["MW"] - mw) for r in rows))
    json.dump(dict(scheme=scheme, MT=MT, MH=MH, rows=rows), open(os.path.join(HERE, "grid82_%s.json" % scheme), "w"), indent=1)
    print("done", scheme, len(rows))
