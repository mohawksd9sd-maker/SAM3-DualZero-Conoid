"""Doc 124 addendum: probe-level solve of the two-brane core. Originator: Shawn Dykes.
L1 is a probe, special Lagrangian in the EXACT one-brane structure of L0 (R^3 x Taub-NUT reduced
on the circle). SO(3) Harvey-Lawson ansatz L = {gamma(s) u}, gamma = a + i b. Free, a few seconds."""
import json, os
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))


def symbolic():
    """Pull-backs at the point u = e1 of S^2 (alpha = pi/2, phi = 0). By SO(3) equivariance of
    omega0, Omega_V and the ansatz, this point is generic; there du/dalpha = -e3, du/dphi = e2."""
    a, b, ad, bd = sp.symbols("a b ad bd", real=True)     # a, b, a', b' at a point of the curve
    V = sp.symbols("V", positive=True)                    # V(b) at that point
    u, ua, up = sp.Matrix([1, 0, 0]), sp.Matrix([0, 0, -1]), sp.Matrix([0, 1, 0])
    JX = sp.Matrix.hstack(ad * u, a * ua, a * up)          # columns d/ds, d/dalpha, d/dphi of X = a u
    JY = sp.Matrix.hstack(bd * u, b * ua, b * up)
    om = [sp.expand(sum(JY[i, p] * JX[i, q] - JY[i, q] * JX[i, p] for i in range(3)))
          for p, q in [(0, 1), (0, 2), (1, 2)]]
    q4 = sp.symbols("q4", positive=True)                  # q4 = V^(1/4)
    E = (JY / q4 + sp.I * q4 * JX)
    detE = sp.expand(E.det())
    A = bd / q4 + sp.I * q4 * ad
    B = b / q4 + sp.I * q4 * a
    AB2 = sp.expand(A * B**2)
    diff_sign = [sp.expand(detE - AB2), sp.expand(detE + AB2)]
    ReAB2 = sp.expand((AB2 + sp.conjugate(AB2)) / 2)
    ident = sp.expand(ReAB2 - q4 * (b**2 * bd / q4**4 - (2 * a * ad * b + a**2 * bd)))
    ok_det = any(d == 0 for d in diff_sign)
    return dict(omega0_pullback=[str(o) for o in om], Omega_equals_pm_AB2=bool(ok_det),
                sign=("+" if diff_sign[0] == 0 else "-"), Re_identity_residual=str(ident),
                pass_=bool(all(o == 0 for o in om) and ok_det and ident == 0))


def G(b, k):
    """G(b) = int_0^b beta^3/(beta + k) d beta; series for b < 0.2 k avoids cancellation."""
    b = np.asarray(b, float)
    x = b / k
    big = b**3 / 3 - k * b**2 / 2 + k**2 * b - k**3 * np.log1p(x)
    bs = np.minimum(b, 0.2 * k)
    ser = sum((-1)**m * bs**(4 + m) / ((4 + m) * k**(m + 1)) for m in range(40))
    return np.where(x < 0.2, ser, big)


def a_closed(b, k, C=0.0):
    return np.sqrt((G(b, k) + C) / b)


def numeric(k=1.0):
    V = lambda b: 1 + k / b
    rhs = lambda b, y: [(b**2 / V(b) - y[0]**2) / (2 * y[0] * b)]
    b0, b1 = 1e-3, 1e4          # integrate outward: the C/b mode decays outward (inward is unstable)
    sol = solve_ivp(rhs, [b0, b1], [float(a_closed(b0, k))], rtol=1e-13, atol=1e-15, dense_output=True, method="DOP853")
    bs = np.geomspace(b1, b0, 400)
    err = float(np.max(np.abs(sol.sol(bs)[0] - a_closed(bs, k)) / (1e-12 + a_closed(bs, k))))
    # far-field normal offset from the pi/3 ray (positive = away from L0)
    off = lambda b: b / 2 - np.sqrt(3) / 2 * a_closed(b, k)
    far = [float(off(b)) for b in (1e2, 1e4, 1e6, 1e8)]
    # near-core behaviour
    bn = np.array([1e-6, 1e-5, 1e-4])
    lead = (a_closed(bn, k) / bn**1.5 * 2 * np.sqrt(k)).tolist()
    tang = [float(np.degrees(np.arctan2(b, a_closed(b, k)))) for b in (1e-6, 1e-3, 1.0, 1e3, 1e6)]
    # C < 0 branch: L1-L2 recombination avoiding the crossing (turning point b*)
    from scipy.optimize import brentq
    bstar = brentq(lambda b: G(b, k) - 0.1, 1e-9, 1e3)
    return dict(kappa=k, ode_vs_closed_rel_err=err, far_offsets=far, target=3 * k / 8,
                near_core_a_over_b32_times_2sqrtk=lead, tangent_angle_deg_at_b=dict(zip(["1e-6", "1e-3", "1", "1e3", "1e6"], tang)),
                C_minus_0p1_turning_point_b=float(bstar), max_offset=float(max(off(np.geomspace(1e-6, 1e8, 2000)))))


def series():
    b, k = sp.symbols("b kappa", positive=True)
    Gs = b**3 / 3 - k * b**2 / 2 + k**2 * b - k**3 * sp.log(1 + b / k)
    a = sp.sqrt(Gs / b)
    off = b / 2 - sp.sqrt(3) / 2 * a
    # O(kappa): G = b^3/3 - kappa b^2/2 + O(kappa^2 (1 + log)); the log term is o(kappa) at fixed b
    off_lin = b / 2 - sp.sqrt(3) / 2 * sp.sqrt((b**3 / 3 - k * b**2 / 2) / b)
    lin = sp.simplify(sp.diff(off_lin, k).subs(k, 0))      # O(kappa) offset: constant in b?
    far = sp.limit(off, b, sp.oo)
    return dict(order_kappa_offset=str(lin), far_offset=str(sp.simplify(far)),
                pass_=bool(sp.simplify(lin - sp.Rational(3, 8)) == 0 and sp.simplify(far - 3 * k / 8) == 0))


def run():
    sym, num, ser = symbolic(), numeric(1.0), series()
    num05 = numeric(0.5)
    P0 = sym["pass_"]
    P1 = sym["pass_"] and num["ode_vs_closed_rel_err"] < 1e-8
    P2 = ser["pass_"] and abs(num05["far_offsets"][-1] - 3 / 16) < 1e-6
    P3 = abs(num["near_core_a_over_b32_times_2sqrtk"][0] - 1) < 1e-2 and num["tangent_angle_deg_at_b"]["1e-6"] > 89.9
    res = dict(symbolic=sym, numeric_kappa1=num, numeric_kappa_half=num05, series=ser,
               P0=P0, P1=P1, P2=P2, P3=P3,
               outcome="PROBE_EXISTS" if (P0 and P1 and P2 and P3) else "PROBE_FAILS",
               E1_full_core="still open (unchanged)", significant=False)
    json.dump(res, open(os.path.join(HERE, "results124_probe.json"), "w"), indent=1, default=str)
    L = ["doc 124 probe addendum (originator: Shawn Dykes)",
         f"P0 Lagrangian automatic: {P0}; P1 Omega|L = A B^2, first integral, ODE vs closed {num['ode_vs_closed_rel_err']:.1e}: {P1}",
         f"P2 far offset (kappa=1/2 i.e. eps=1): {num05['far_offsets']} target 3/16; O(kappa) offset {ser['order_kappa_offset']} (constant); {P2}",
         f"P3 near core a ~ b^1.5/(2 sqrt kappa): ratio {num['near_core_a_over_b32_times_2sqrtk'][0]:.5f}; tangent angles {num['tangent_angle_deg_at_b']}: {P3}",
         f"max offset {num['max_offset']:.6f} (kappa=1, approaches 3/8 monotonically)",
         f"outcome {res['outcome']}; full backreacted core still open; significant False"]
    open(os.path.join(HERE, "log124_probe.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    return res


if __name__ == "__main__":
    run()
