"""Doc 138 addendum (exploratory, disclosed): the one interior critical point seen in a scratch run after the criteria
were committed (FB_gluino, AdS). Reproduced here and recorded with its slice distance. Originator: Shawn Dykes."""
import json, os, sys
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import select138 as s, model138 as m


def run():
    s.rng = np.random.default_rng(138)
    s.framework("FA_flux"); s.framework("FC_racetrack"); M = s.framework("FB_gluino")
    rng = np.random.default_rng(1); out = []
    for k in range(2):
        x0 = np.r_[rng.normal(0, .3, 5), rng.uniform(0.8, 3, 4), 0.1]
        s0 = np.linalg.norm(m.grad_np(M, x0))
        r = least_squares(lambda x: m.grad_np(M, x) / s0 if M.ok(x) else np.full(10, 1e3), x0,
                          bounds=([-3] * 5 + [0.3] * 4 + [-5], [3] * 5 + [12] * 4 + [5]), xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=150)
        rel, V = s.rel_crit(M, r.x)
        if rel < 1e-6:
            x = r.x; gm = m.grad_mp(M, x)
            relmp = float(np.max(np.abs(gm * np.r_[x[5:9], x[5:9], 1.0, 1.0])) / abs(V))
            T0, T1, Ph = complex(x[0], x[5]), complex(x[1], x[6]), complex(x[4], x[9])
            d1, d2, g = s.slice_distance(T0, T1)
            xk = complex(np.exp(2j * np.pi * Ph / T1))
            out.append(dict(x=x.tolist(), V=V, rel_np=rel, rel_mp=relmp, d_fd=d1, d_j=d2, xk=[xk.real, xk.imag], params=M.p))
    res = dict(points=out, note="exploratory; one parameter set; not part of the pre-registered S3 ensemble")
    json.dump(res, open(os.path.join(HERE, "extra138.json"), "w"), indent=1, default=str)
    print(json.dumps(res, default=str)[:1500])
    return res


if __name__ == "__main__":
    run()
