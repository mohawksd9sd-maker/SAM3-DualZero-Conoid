"""Doc 144 A2 (brane-circle monodromy) and A3 (symmetric-criticality method check). Originator: Shawn Dykes.
Criteria: criteria144.json (commit 5f6d48b)."""
import json, math, os, sys
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc129"))
import flux129 as d129

k = sp.Rational(1, 4)


# ---------------- A2 way 1: symbolic monodromy ----------------
def A2_symbolic():
    b1, v1, w, u, s, n, Lp = sp.symbols("b1 v1 w u s n L", real=True)
    t1 = b1 + sp.I * v1; Phi = w + sp.I * u; N = s + sp.I * n
    X = lambda nn, uu, vv: nn - k * uu**2 / vv
    out = {}
    for name, shift_phi in (("full_period", Phi + Lp * t1), ("half_period_mirror", -Phi + Lp * t1)):
        un = sp.im(sp.expand(shift_phi)); un = sp.simplify(un)
        # required change of Im N so that X is invariant
        dn = sp.simplify(k * (un**2 - u**2) / v1)
        # holomorphic candidate: replace u -> Im Phi, v1 -> Im t1 structure: dN = k*(shift_phi^2 - Phi^2)/t1? test the linear forms
        if name == "full_period":
            dN = k * (2 * Phi * Lp + t1 * Lp**2)
        else:
            dN = k * (t1 * Lp**2 - 2 * Phi * Lp)
        ok_im = sp.simplify(sp.im(sp.expand(dN)) - dn) == 0
        # DGKT W = e0 + e.t - m0 kappa t1 t2 t3 - 2 p N : Phi-independent, so Delta W = -2 p dN
        p = sp.symbols("p", real=True)
        dW_dgkt = sp.expand(-2 * p * dN)
        # M-theory (doc 130): W = c + N0 T0 + Na.T + ND Phi^2/T1, compensation T0 -> T0 + dN (same structure, X = s0 - k u^2/v1)
        N0, ND = sp.symbols("N0 ND", real=True)
        T1 = t1
        dW_m = sp.simplify(sp.expand(N0 * dN + ND * (shift_phi**2 - Phi**2) / T1))
        tuned = sp.simplify(dW_m.subs(ND, -k * N0))
        out[name] = dict(compensation_dN=str(dN), Im_dN_matches_required=bool(ok_im),
                         Delta_W_DGKT=str(sp.factor(dW_dgkt)), Delta_W_DGKT_zero_only_if_p0=bool(sp.simplify(dW_dgkt.subs(p, 0)) == 0 and sp.simplify(dW_dgkt) != 0),
                         Delta_W_Mtheory=str(sp.factor(dW_m)), Mtheory_tuned_ND_eq_minus_k_N0_gives_zero=bool(tuned == 0),
                         Mtheory_generic_nonzero=bool(sp.simplify(dW_m.subs({ND: 1, N0: 1})) != 0))
    # uniqueness: dN is fixed up to a real constant by holomorphy (Im part fixed); a real constant shifts W by -2p*const only
    out["uniqueness"] = "Im dN is fixed by K-invariance; a holomorphic function with given imaginary part is unique up to a real constant, which cannot cancel the Phi-dependent part of Delta W"
    return out


# ---------------- A2 way 2: positivity forbids a periodic Kahler potential on the brane circle ----------------
def A2_positivity(rng=np.random.default_rng(3)):
    """For any K(u) with K_uu > 0 on the whole circle, dK/du(u + P) - dK/du(u) = int K_uu > 0, so K is not periodic.
    Conversely every periodic f(u) has f'' < 0 somewhere. Check numerically: (i) the doc 129 K; (ii) 200 random periodic
    candidates f(u) = sum_m a_m cos(2 pi m u / P) + b_m sin(...) in X = n - k f(u)/v1: each has a region where the brane metric
    K_{Phi Phibar} = (1/4) K_uu is negative."""
    v1, n = math.sqrt(5), 4 * math.sqrt(5); P = v1
    us = np.linspace(0, P, 4001)
    def Kuu(fvals, h):
        K = -4 * np.log(n - 0.25 * fvals / v1)
        return np.gradient(np.gradient(K, h), h)
    h = us[1] - us[0]
    K129 = Kuu(us**2, h)
    integral = float(np.trapezoid(K129, us)) if hasattr(np, "trapezoid") else float(np.trapz(K129, us))
    neg_counts = 0; ntest = 200
    for _ in range(ntest):
        M = rng.integers(1, 6)
        f = np.zeros_like(us)
        for m in range(1, M + 1):
            f += rng.normal() * np.cos(2 * math.pi * m * us / P) + rng.normal() * np.sin(2 * math.pi * m * us / P)
        f = f * 0.5 + 1.0
        kk = Kuu(f, h)[5:-5]
        if np.min(kk) < 0: neg_counts += 1
    return dict(doc129_metric_min=float(K129[5:-5].min()), doc129_int_Kuu_over_period=integral,
                analytic_int=float(-4 * (2 * 0.25 * P / v1) / (n - 0.25 * P**2 / v1) * -1),
                periodic_candidates=ntest, periodic_with_negative_metric_somewhere=neg_counts,
                pass_=bool(K129[5:-5].min() > 0 and integral > 0 and neg_counts == ntest))


# ---------------- A2 numeric cross-check: reduced potential slope at the half period (doc 129 model) ----------------
def A2_reduced_slope():
    out = {}
    for name, e in (("susy", -3.0), ("non_susy", 3.0)):
        M = d129.Model([e] * 3)
        def g9(y, uu, hh=1e-6):
            x = np.r_[y[:9], uu]; g = np.zeros(9)
            for i in range(9):
                ei = np.zeros(10); ei[i] = hh * max(1, abs(x[i])); g[i] = (M.V(x + ei) - M.V(x - ei)) / (2 * ei[i])
            return g
        y = np.array([0, 0, 0, 0, 0, math.sqrt(5), math.sqrt(5), math.sqrt(5), 4 * math.sqrt(5)])
        if name == "non_susy": y[8] = 4 / 5 * math.sqrt(5)**3
        rows = []
        step = 0.02
        for uu in np.arange(0, 1.3 + 1e-9, step):
            r = least_squares(lambda z: g9(z, uu) if M.ok(np.r_[z, uu]) else np.full(9, 1e3), y, x_scale="jac",
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            if not (np.max(np.abs(g9(r.x, uu))) < 1e-8): break
            y = r.x; rows.append((float(uu), float(M.V(np.r_[r.x, uu])), float(r.x[5])))
        us = np.array([r[0] for r in rows]); Vs = np.array([r[1] for r in rows]); v1s = np.array([r[2] for r in rows])
        dV = np.gradient(Vs, us)
        # half period in the two normalisations (L = 1 or L = 1/2 in units u = v1 y), using v1 at the vacuum
        v1v = v1s[0]
        rec = dict(tracked_to=float(us[-1]), v1_at_vacuum=float(v1v))
        for lab, uh in (("u_half_L1", v1v / 2), ("u_half_L1/2", v1v / 4)):
            if uh <= us[-1]:
                j = int(np.argmin(np.abs(us - uh)))
                rec[lab] = dict(u=float(us[j]), dVdu=float(dV[j]), dVdu_over_V=float(dV[j] / abs(Vs[0])))
        rec["slope_nonzero_at_half_periods"] = bool(all(abs(rec[l]["dVdu_over_V"]) > 1e-4 for l in ("u_half_L1", "u_half_L1/2") if l in rec))
        out[name] = rec
    out["pass_"] = bool(all(out[n]["slope_nonzero_at_half_periods"] and ("u_half_L1/2" in out[n]) for n in ("susy", "non_susy")))
    return out


# ---------------- A3: symmetric criticality method check in the doc 129 model ----------------
v1s, v2s, v3s, ns, us_ = sp.symbols("v1 v2 v3 n u", real=True)
bsym = sp.symbols("b", real=True)
KD = -sp.log(v1s) - sp.log(v2s) - sp.log(v3s) - 4 * sp.log(ns - sp.Rational(1, 4) * us_**2 / v1s - bsym * (us_**2 / v1s)**2)
IMV = [v1s, v2s, v3s, ns, us_]
dKD = sp.lambdify(IMV + [bsym], [sp.diff(KD, q) for q in IMV], "numpy")


class Deformed(d129.Model):
    def __init__(self, e, a1=0.0, a2=0.0, a4=0.0, b=0.0):
        super().__init__([e] * 3); self.a1, self.a2, self.a4, self.b = a1, a2, a4, b

    def W(self, z):
        return super().W(z) + self.a1 * z[4] + self.a2 * z[4]**2 + self.a4 * z[4]**4

    def dW(self, z):
        d = super().dW(z); d = np.array(d, complex)
        d[4] += self.a1 + 2 * self.a2 * z[4] + 4 * self.a4 * z[4]**3
        return d

    def ok(self, x):
        return min(x[5], x[6], x[7]) > 0 and x[8] - 0.25 * x[9]**2 / x[5] - self.b * (x[9]**2 / x[5])**2 > 0

    def F(self, x):
        z = self.fields(x); im = x[5:]
        Ki = -0.5j * np.array(dKD(*im, self.b))
        return self.dW(z) + Ki * self.W(z)


def A3(rng=np.random.default_rng(1440)):
    e = -3.0; v_an = math.sqrt(5); n_an = 4 * math.sqrt(5)
    def solve(M, nst=4):
        sols = []
        for _ in range(nst):
            x0 = [rng.normal(0, .1), rng.normal(0, .1), rng.normal(0, .1), rng.normal(0, .2), rng.normal(0, .1),
                  v_an * rng.uniform(.8, 1.2), v_an * rng.uniform(.8, 1.2), v_an * rng.uniform(.8, 1.2), n_an * rng.uniform(.8, 1.2), rng.uniform(-.6, .6)]
            r = least_squares(lambda x: np.r_[M.F(x).real, M.F(x).imag] if M.ok(x) else np.full(10, 1e3), x0,
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
            if np.max(np.abs(r.fun)) < 1e-10 and M.ok(r.x): sols.append(r.x)
        return sols
    even, odd = [], []
    for i in range(10):
        a2 = complex(rng.normal(0, .3), rng.normal(0, .3)); a4 = complex(rng.normal(0, .05), rng.normal(0, .05)); b = abs(rng.normal(0, .02))
        sols = solve(Deformed(e, a2=a2, a4=a4, b=b))
        even.append(dict(n=len(sols), max_abs_Phi=float(max(abs(complex(s[4], s[9])) for s in sols)) if sols else None))
    for i in range(10):
        a1 = complex(rng.normal(0, .3), rng.normal(0, .3))
        sols = solve(Deformed(e, a1=a1))
        odd.append(dict(n=len(sols), min_abs_u=float(min(abs(s[9]) for s in sols)) if sols else None))
    # way 2: F_Phi at Phi = 0 for an even deformation, other fields at the undeformed analytic vacuum, vs odd
    M_even = Deformed(e, a2=0.4 + 0.2j, a4=0.05j, b=0.01); M_odd = Deformed(e, a1=0.3)
    x0 = np.array([0, 0, 0, 0, 0, v_an, v_an, v_an, n_an, 0.0])
    FPhi_even = abs(M_even.F(x0)[4]); FPhi_odd = abs(M_odd.F(x0)[4])
    even_ok = all(r["n"] > 0 and r["max_abs_Phi"] < 1e-9 for r in even)
    odd_literal = all(r["n"] == 0 or r["min_abs_u"] > 1e-6 for r in odd)       # registered wording (vacuous if no solutions)
    odd_nonvacuous = odd_literal and any(r["n"] > 0 for r in odd)
    # SUPPLEMENTARY (not pre-registered; disclosed): the registered odd control used complex a1 and found no SUSY point.
    # Reason: at the vacuum W is purely imaginary and K_Phi is real-proportional, so F_Phi = a1 + K_Phi W needs Im a1 = 0.
    # (i) real a1: SUSY solve; (ii) complex a1: critical points of V (gradient route).
    sup_real = []
    for i in range(10):
        a1 = float(rng.normal(0, .3))
        sols = solve(Deformed(e, a1=a1))
        sup_real.append(dict(a1=a1, n=len(sols), min_abs_u=float(min(abs(s[9]) for s in sols)) if sols else None))
    sup_cplx = []
    for i in range(4):
        a1 = complex(rng.normal(0, .1), rng.normal(0, .1)); M = Deformed(e, a1=a1)
        def grad(x, h=1e-6):
            g = np.zeros(10)
            for j in range(10):
                ej = np.zeros(10); ej[j] = h * max(1, abs(x[j])); a, b_ = M.V(x + ej), M.V(x - ej)
                g[j] = (a - b_) / (2 * ej[j]) if np.isfinite(a) and np.isfinite(b_) else 1e3
            return g
        x0 = np.array([0, 0, 0, 0, 0, v_an, v_an, v_an, n_an, 0.05])
        r = least_squares(grad, x0, x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        conv = bool(M.ok(r.x) and np.max(np.abs(grad(r.x))) < 1e-9)
        sup_cplx.append(dict(a1=[a1.real, a1.imag], converged=conv, u=float(r.x[9]) if conv else None))
    # (ii) is reported only: the gradient route did not converge to 1e-9 (disclosed); the verdict uses (i).
    sup_ok = all(r["n"] > 0 and r["min_abs_u"] > 1e-6 for r in sup_real) and all((not r["converged"]) or abs(r["u"]) > 1e-6 for r in sup_cplx)
    return dict(even=even, odd=odd, FPhi_at_Phi0_even=float(FPhi_even), FPhi_at_Phi0_odd=float(FPhi_odd),
                even_must_pass=bool(even_ok), odd_must_fail_literal=bool(odd_literal), odd_must_fail_nonvacuous=bool(odd_nonvacuous),
                supplementary_odd_real_a1=sup_real, supplementary_odd_complex_a1_critical_points=sup_cplx, supplementary_ok=bool(sup_ok),
                pass_literal=bool(even_ok and odd_literal and FPhi_even < 1e-14 and FPhi_odd > 1e-3),
                pass_=bool(even_ok and odd_literal and FPhi_even < 1e-14 and FPhi_odd > 1e-3 and sup_ok))


def run():
    res = dict(A2_symbolic=A2_symbolic(), A2_positivity=A2_positivity(), A2_reduced_slope=A2_reduced_slope(), A3=A3())
    s = res["A2_symbolic"]
    a2ok = all(s[k]["Im_dN_matches_required"] and s[k]["Delta_W_DGKT_zero_only_if_p0"] and s[k]["Mtheory_tuned_ND_eq_minus_k_N0_gives_zero"]
               and s[k]["Mtheory_generic_nonzero"] for k in ("full_period", "half_period_mirror"))
    res["A2_pass"] = bool(a2ok and res["A2_positivity"]["pass_"] and res["A2_reduced_slope"]["pass_"])
    res["A3_pass"] = res["A3"]["pass_"]
    json.dump(res, open(os.path.join(HERE, "a23_results144.json"), "w"), indent=1, default=str)
    return res


if __name__ == "__main__":
    r = run()
    print(json.dumps(r, indent=1, default=str)[:6000])
