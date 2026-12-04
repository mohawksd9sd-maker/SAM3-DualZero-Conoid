"""Doc 90 part 1: tan(beta) from m_b(m_b) through the spectral H_d condition 11 y_b^2 + y_tau^2 = (20/3) g_2^2 at Lambda,
with the full resummed tan(beta)-enhanced threshold Delta_b (gluino-sbottom, higgsino-stop, wino-squark; thr72) and
its uncertainty.  Re-uses the doc 83 chain (SMDR inputs, 2L gauge thresholds) at FIXED M_S = doc 83 solution, and
varies one ingredient at a time.  Framework / questions: Shawn Dykes."""
import json, math, os, sys, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(EXP, "doc83"))
import unif83 as U                    # noqa: E402  (sets up paths, h75, smdr82, thresholds83)
T, C, R2, smdr82 = U.T, U.C, U.R2, U.smdr82
D83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
R77 = json.load(open(os.path.join(EXP, "doc77", "results_rerun77.json")))
VAR = {}          # active variation (module global; one per worker process)


def thr_var(sm, tanb, sp, M_S):
    r = U.thresholds83(sm, tanb, sp, M_S)
    v = VAR
    if any(k in v for k in ("db_scale", "qcd_scale", "hig_scale", "win_scale")):
        q = r["Db_qcd"] * v.get("qcd_scale", 1.0)
        h = r["Db_hig"] * v.get("hig_scale", 1.0)
        w = r["Db_win"] * v.get("win_scale", 1.0)
        r["Delta_b"] = (q + h + w) * v.get("db_scale", 1.0)
    if "tau_scale" in v:
        r["Delta_tau"] *= v["tau_scale"]
    if v.get("no_resum"):        # non-resummed: y_b = m_b/(v cb) (1 - Delta_b) instead of 1/(1+Delta_b)
        r["Delta_b"] = 1.0 / (1.0 - r["Delta_b"]) - 1.0
    if "yb_scale" in v:          # m_b(m_b) input variation, applied as a y_b(M_S) rescaling
        r["d_ne_b"] = (1 + r["d_ne_b"]) * v["yb_scale"] - 1
    return r


def job(a):
    tag, name, var = a
    t0 = time.time()
    VAR.clear(); VAR.update(var)
    G = smdr82.Grid("base"); G.install(U._th)
    C.set_matching = lambda mode="doc60": None; R2.set_matching = C.set_matching
    T.thresholds72 = thr_var
    r83 = D83[tag]
    G.Mh_guess = r83["Mh"]
    sp = T.Spec(**R77[tag]["v4_ewsb2"]["spec"])
    r = T.solve72(r83["M_S"], sp, alpha_s=var.get("alpha_s", 0.1180), **R2.FULL)
    keep = {k: r.get(k) for k in ("ok", "tanb", "Mt", "Mh", "unif_mismatch", "Delta_b", "Db_qcd", "Db_hig", "Db_win", "Delta_tau", "d_ne_b")}
    return dict(tag=tag, name=name, var=var, res=keep, seconds=time.time() - t0)


V = {"base": {}, "db+10": {"db_scale": 1.1}, "db-10": {"db_scale": 0.9}, "qcd+15": {"qcd_scale": 1.15},
     "qcd-15": {"qcd_scale": 0.85}, "tau0": {"tau_scale": 0.0}, "tau2": {"tau_scale": 2.0}, "noresum": {"no_resum": True},
     "as+": {"alpha_s": 0.1189}, "as-": {"alpha_s": 0.1171}, "nodb": {"db_scale": 0.0},
     "mb+": {"yb_scale": 1 + 0.007 / 4.183}, "mb-": {"yb_scale": 1 - 0.007 / 4.183}}

if __name__ == "__main__":
    tags = sys.argv[1].split(",")
    names = sys.argv[2].split(",")
    jobs = [(t, n, V[n]) for t in tags for n in names]
    out = []
    fn = os.path.join(HERE, sys.argv[3] if len(sys.argv) > 3 else "results_db90.json")
    with Pool(min(8, len(jobs))) as p:
        for o in p.imap_unordered(job, jobs):
            out.append(o); r = o["res"]
            print(o["tag"], o["name"], "tanb=%.3f Mt=%.3f Mh=%.3f Db=%.4f (q %.4f h %.4f w %.4f) Dtau=%.4f mis=%.2e (%.0f s)" % (
                r["tanb"], r["Mt"], r["Mh"], r["Delta_b"], r["Db_qcd"], r["Db_hig"], r["Db_win"], r["Delta_tau"], r["unif_mismatch"], o["seconds"])
                if r.get("ok") else "FAILED", flush=True)
            old = json.load(open(fn)) if os.path.exists(fn) else []
            json.dump(old + [o], open(fn, "w"), indent=1, default=float)
