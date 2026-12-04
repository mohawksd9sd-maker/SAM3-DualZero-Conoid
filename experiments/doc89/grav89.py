"""Doc 89: what the model says about the LSP and the gravitino mass.  Framework/questions: Shawn Dykes.
1. Stable-stau abundance per point (our micrOMEGAs yields, via the doc 84 Omega_NTP limit and doc 88 spectral line).
2. Gaugino-mediation-like estimate m_3/2 ~ M12 Lambda/(sqrt3 Mbar_P) [C] at the doc 83 scale, against the doc 87 windows.
3. Gauge-mediation messenger bound implied by a boundary at Lambda.
4. Neutral-LSP alternatives from the doc 88 continuous scan and spectral line."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); EXP = os.path.join(HERE, "..")
MP = 2.435e18          # reduced Planck mass [I]
d83 = {o["tag"]: o["res"] for o in json.load(open(os.path.join(EXP, "doc83", "results_unif83.json"))) if o["method"] == "full:base"}
r75 = {}
for f in ("results_route2.json", "results_route2_batch2.json"):
    for o in json.load(open(os.path.join(EXP, "higgs_routes_75", f))):
        if o["ok"]:
            r75[(o["b"]["m0"], o["b"]["A0"])] = o["info"]["MS_over_M12"]
TAGPT = {"r2_0.5_0": (0.5, 0.0), "r2_0.75_-0.2": (0.75, -0.2), "b2_0.3_-0.6": (0.3, -0.6), "b2_0.8_-0.6": (0.8, -0.6), "b2_0_0": (0.0, 0.0)}
j87 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc87", "results_inj87.json")))["points"]}
d84 = {p["tag"]: p for p in json.load(open(os.path.join(EXP, "doc84", "results_grav84.json")))["points"]}
sys_path = os.path.join(EXP, "doc84"); import sys; sys.path.insert(0, sys_path)
import grav84 as GV   # noqa: E402
out = dict(points={})
for t, p in TAGPT.items():
    M12 = d83[t]["M_S_phys"] / r75[p]
    m32 = M12 * d83[t]["Lambda"] / (math.sqrt(3) * MP)
    m = d84[t]["m_stau"]
    om_stau = 0.120 * m / j87[t]["ntp_doc84_mG_limit"]          # Omega_stau h^2 if the stau were stable (our yield)
    nom = j87[t]["variants"]["nominal"]["combined"]; con = j87[t]["variants"]["conservative"]["combined"]
    tau = GV.lifetime_s(m, m32)
    out["points"][t] = dict(M12=M12, Lambda=d83[t]["Lambda"], m32_gaugino_med=m32, tau_s=tau, omega_stau_if_stable=om_stau,
                            omega_ntp=om_stau * m32 / m, ceiling_nominal=nom["mG_ceiling"], ceiling_conservative=con["mG_ceiling"],
                            inside_window=m32 < con["mG_ceiling"], gravity_med_m32_over_mstau=M12 / m)
    print(t, "M12=%.0f m32=%.1f GeV tau=%.0f s Omega_stau(stable)=%.3f window<= %.1f (cons) inside=%s  M12/m_stau=%.1f" % (
        M12, m32, tau, om_stau, con["mG_ceiling"], m32 < con["mG_ceiling"], M12 / m))
# gauge mediation: M12 ~ (alpha/4pi) F/M_mess, m32 = F/(sqrt3 MP): m32 <= ceiling needs M_mess <= ceiling/M12 * sqrt3 MP * alpha/(4pi)
aG = 1 / 25.0
for t in TAGPT:
    q = out["points"][t]
    q["gmsb_Mmess_max"] = q["ceiling_conservative"] / q["M12"] * math.sqrt(3) * MP * aG / (4 * math.pi)
    q["gmsb_Mmess_over_Lambda"] = q["gmsb_Mmess_max"] / q["Lambda"]
s88 = json.load(open(os.path.join(EXP, "doc88", "results_sum88.json")))
sc = json.load(open(os.path.join(EXP, "doc88", "results_scan88_fine.json")))["rows"]
v = [r for r in sc if r["valid"]]
out["scan"] = dict(n_valid=len(v), n_stau_lsp=sum(r["lsp"] == "stau1" for r in v), n_bino_lsp=sum(r["lsp"] == "chi1" for r in v),
                   min_snutau_minus_stau=min(r["snutau"] - r["stau1"] for r in v), min_mu_minus_M1=min(abs(r["mu"]) - r["chi1"] for r in v))
fine = s88["spectral_bc"]["fine"]
bino = [r for r in fine if r["valid"] and r["lsp"] == "~o1" or (r["valid"] and r.get("chi1") and r["stau1"] > r["chi1"])]
out["spectral_line"] = dict(min_omega_bino=min(r["omega_full"] for r in bino), at=[(r["var"], r["delta"]) for r in bino if r["omega_full"] == min(x["omega_full"] for x in bino)],
                            omega_stau_delta0={r["var"]: r["omega_full"] for r in fine if abs(r["delta"]) < 1e-9})
json.dump(out, open(os.path.join(HERE, "results_grav89.json"), "w"), indent=1, default=float)
print(json.dumps({k: out[k] for k in ("scan", "spectral_line")}, indent=1, default=float))
for t in TAGPT:
    print(t, "GMSB messenger scale max %.2e GeV = %.1e Lambda" % (out["points"][t]["gmsb_Mmess_max"], out["points"][t]["gmsb_Mmess_over_Lambda"]))
