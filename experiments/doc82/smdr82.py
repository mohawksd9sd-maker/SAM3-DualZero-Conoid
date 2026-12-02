"""Doc 82: full-SMDR pole <-> MS-bar(Q = M_t) matching for the SAM-3 unification loop (add-only; nothing in
open_routes_72/common.py is changed).  The couplings come from SMDR v1.3 calc_fit evaluated on a dense (M_t, M_h)
grid (grid82.py) and interpolated with cubic splines (bicubic in M_t, cubic in M_h); the interpolation error is
checked against direct calc_fit calls in check_interp82.py.  lambda -> M_h and y_t -> M_t are inverted on the
same grid, so every step uses one electroweak input set.  Framework/questions: Shawn Dykes."""
import json, os
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
COUPL = ("lambda", "yt", "g2", "gY", "g3", "yb", "ytau", "MW", "GF")


class Grid:
    def __init__(self, scheme):
        d = json.load(open(os.path.join(HERE, "grid82_%s.json" % scheme)))
        self.scheme, self.MT, self.MH = scheme, np.array(d["MT"]), np.array(d["MH"])
        idx = {(r["Mt"], r["Mh"]): r for r in d["rows"]}
        self.sp = {}
        for k in COUPL:
            Z = np.array([[idx[(t, h)][k] for h in self.MH] for t in self.MT])
            self.sp[k] = RectBivariateSpline(self.MT, self.MH, Z, kx=3, ky=3, s=0)
        self.Mh_guess = 125.1

    def val(self, k, Mt, Mh):
        """Spline inside the grid; linear extrapolation from the edge outside (only reached while bracketing)."""
        t0, t1, h0, h1 = self.MT[0], self.MT[-1], self.MH[0], self.MH[-1]
        tc, hc = min(max(Mt, t0), t1), min(max(Mh, h0), h1)
        v = float(self.sp[k].ev(tc, hc))
        if Mt != tc:
            v += float(self.sp[k].ev(tc, hc, dx=1)) * (Mt - tc)
        if Mh != hc:
            v += float(self.sp[k].ev(tc, hc, dy=1)) * (Mh - hc)
        return v

    def msbar_at_Mt(self, p):
        return {k: self.val(k, p.Mt, self.Mh_guess) for k in ("lambda", "yt", "g2", "gY", "g3", "yb", "ytau")}

    def Mh_from_lambda(self, lam, Mt):
        return brentq(lambda h: self.val("lambda", Mt, h) - lam, 100.0, 150.0, xtol=1e-6)

    def Mt_from_yt(self, yt, alpha_s=0.1180):
        return brentq(lambda t: self.val("yt", t, self.Mh_guess) - yt, 150.0, 200.0, xtol=1e-6)

    def install(self, th):
        th.msbar_at_Mt, th.Mh_from_lambda, th.Mt_from_yt = self.msbar_at_Mt, self.Mh_from_lambda, self.Mt_from_yt
