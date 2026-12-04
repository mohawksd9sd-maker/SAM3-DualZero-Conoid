"""Doc 90 part 2: is the f_2 moment of the spectral cutoff function free?  No: the SAME spectral action Tr f(D/Lambda)
gives the Einstein-Hilbert term.  CCM normalisation (Chamseddine-Connes-Marcolli 2007 [R, form of the heat-kernel
coefficients]):  1/(2 kappa0^2) = (96 f2 Lambda^2 - f0 c)/(24 pi^2),  g^2 f0/(2 pi^2) = 1/4  (g = unified coupling at Lambda),
c = Tr(M M^dagger) >= 0 (Majorana masses), f2 = int_0^inf f(u) du > 0 for the positive cutoff f [CC97].
=> f2 Lambda^2 >= pi^2 Mbar_P^2 / 8  (equality for c = 0), and the BvdBvS universal scalar term
   -4 (f2/f0) Lambda^2 (doc 88 delta = -4 (f2/f0) Lambda^2 / M^2) is fixed, not free.
Framework / questions: Shawn Dykes."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
MP = 2.435e18                      # reduced Planck mass [I]
sh = json.load(open(os.path.join(HERE, "results_sshd90.json")))
base = [o for o in sh if o["name"] == "base" and o["tag"] == "r2_0.5_0"][0]
g = base["g2_L"]                   # unified coupling at Lambda from our SOFTSUSY run (g1 = g2 = g3 there to < 0.5 %)
M = base["M12"]                    # gaugino mass parameter at Lambda (doc 90 H_d solution)
Lam = 7.428191116761636e15
f0 = math.pi ** 2 / (2 * g * g)
f2L2_min = math.pi ** 2 * MP ** 2 / 8
ratio = f2L2_min / f0              # (f2/f0) Lambda^2, lower bound
out = dict(g_Lambda=g, f0=f0, f2Lambda2_min=f2L2_min, f2_over_f0_Lambda2_min=ratio, f2_min_at_Lambda=f2L2_min / Lam ** 2,
           M12=M, delta_derived_max=-4 * ratio / M ** 2, scalar_m2_universal_max=-4 * ratio, scalar_mass_tachyonic_GeV=math.sqrt(4 * ratio),
           higgs_ccm_mu0_GeV=math.sqrt(2 * ratio), doc88_valid_delta=[-0.7, 0.4],
           tuning_needed=(0.4 * M ** 2) / (4 * ratio))
for k, v in out.items():
    print(k, v)
json.dump(out, open(os.path.join(HERE, "results_f2_90.json"), "w"), indent=1)
