"""Doc 90 summary: tan(beta) budget (doc 83 chain variations), SOFTSUSY H_d-consistent solutions and Bs->mumu bands,
plane scan, bino-strip relic density, f_2 from Newton's constant.  Framework / questions: Shawn Dykes."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ss_hd90 as S                       # noqa: E402
LIM = 3.25e-9 + 2 * math.hypot(0.285e-9, 0.12e-9)    # LHCb Nov 2026 + SM error, as doc 88
NORM = 3.64 / 3.41289                                # micrOMEGAs -> SM normalisation at the decoupled point [C], doc 88
db = json.load(open(os.path.join(HERE, "results_db90.json")))
sh = json.load(open(os.path.join(HERE, "results_sshd90.json")))
hs = json.load(open(os.path.join(HERE, "results_hdscan90.json")))
rl = json.load(open(os.path.join(HERE, "results_relic90.json")))
f2 = json.load(open(os.path.join(HERE, "results_f2_90.json")))
TAGS = list(S.PT)
out = dict(limit_bsmumu=LIM, chain={}, softsusy={}, spectra={})
for t in TAGS:
    d = {o["name"]: o["res"] for o in db if o["tag"] == t}
    b = d["base"]["tanb"]
    up = lambda n: d[n]["tanb"] - b
    budget = dict(qcd15=max(abs(up("qcd+15")), abs(up("qcd-15"))), ew10=max(abs(up("db+10")), abs(up("db-10"))) * 0.0,
                  tau=max(abs(up("tau0")), abs(up("tau2"))), mb=max(abs(up("mb+")), abs(up("mb-"))))
    s = {o["name"]: o for o in sh if o["tag"] == t and "error" not in o}
    sb = s["base"]["tanb_MSUSY"]
    method_gap = b - sb
    sig = math.sqrt(budget["qcd15"] ** 2 + budget["tau"] ** 2 + budget["mb"] ** 2 + (0.5 * method_gap) ** 2 + 0.37 ** 2)
    out["chain"][t] = dict(tanb=b, Delta_b=d["base"]["Delta_b"], Db_qcd=d["base"]["Db_qcd"], Db_hig=d["base"]["Db_hig"], Db_win=d["base"]["Db_win"],
                           Delta_tau=d["base"]["Delta_tau"], tanb_noDb=d["nodb"]["tanb"], tanb_noresum=d["noresum"]["tanb"], budget=budget,
                           alpha_s_from_softsusy=0.37)
    bs = {n: o["bsmumu"] * NORM for n, o in s.items()}
    out["softsusy"][t] = dict(tanb_MS=sb, method_gap=method_gap, tanb_combined=0.5 * (b + sb), sigma_tanb=sig,
                              mA=s["base"]["mA"], mA_range=[min(o["mA"] for o in s.values()), max(o["mA"] for o in s.values())],
                              bsmumu=bs["base"], bsmumu_range=[min(bs.values()), max(bs.values())], excluded_central=bs["base"] > LIM,
                              excluded_all_variants=min(bs.values()) > LIM, variants=sorted(s))
    S.D83["x"] = S.D83[t]; S.PT["x"] = S.PT[t]
    r = S.run("x", s["base"]["tanb_MZ"], s["base"]["M12"], at_lambda=False)
    out["spectra"][t] = {k: r.get(k) for k in ("stau1", "chi1", "gluino", "stop1", "mA", "h", "M_S")}
ok = [o for o in hs if o["ok"]]
out["plane"] = dict(n=len(hs), n_valid=len(ok), n_bs_excluded=sum(o["bsmumu_norm"] * 1e-9 > LIM for o in ok),
                    excluded=[(o["m0"], o["A0"]) for o in ok if o["bsmumu_norm"] * 1e-9 > LIM],
                    tanb_MS_range=[min(o["tanb_MS"] for o in ok), max(o["tanb_MS"] for o in ok)],
                    n_bino_lsp=sum(o["chi1"] < o["stau1"] for o in ok),
                    m0_min_bino_lsp=min(o["m0"] for o in ok if o["chi1"] < o["stau1"]))
bino = [q for q in rl if q["dm"] > 0]
out["relic"] = dict(min_omega_bino=min(q["omega_full"] for q in bino), at=[(q["m0"], q["A0"], q["dm"]) for q in bino if q["omega_full"] == min(x["omega_full"] for x in bino)][0],
                    min_omega_stau_lsp=min(q["omega_full"] for q in rl if q["dm"] < 0))
out["f2"] = f2
json.dump(out, open(os.path.join(HERE, "results_sum90.json"), "w"), indent=1, default=float)
for t in TAGS:
    c, s, sp = out["chain"][t], out["softsusy"][t], out["spectra"][t]
    print("%-13s chain tanb=%.2f (Db=%.3f: q %.3f h %.3f w %.3f; noDb %.2f) | SOFTSUSY tanb=%.2f gap=%.2f -> tanb=%.1f+-%.1f | mA=%.0f [%.0f,%.0f] Bs=%.2f [%.2f,%.2f] excl=%s" % (
        t, c["tanb"], c["Delta_b"], c["Db_qcd"], c["Db_hig"], c["Db_win"], c["tanb_noDb"], s["tanb_MS"], s["method_gap"], s["tanb_combined"], s["sigma_tanb"],
        s["mA"], *s["mA_range"], s["bsmumu"] * 1e9, s["bsmumu_range"][0] * 1e9, s["bsmumu_range"][1] * 1e9, s["excluded_central"]))
    print("    spectrum:", {k: round(v) if v and k != "h" else v for k, v in sp.items()})
print(out["plane"]); print(out["relic"])
