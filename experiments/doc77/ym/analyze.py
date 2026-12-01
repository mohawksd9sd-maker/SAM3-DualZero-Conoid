"""Analysis of the SU(2) runs (doc 77 item 3 / doc 79).  Jackknife over bins.
0++ : GEVP on the 3 smearing levels of the A1++ spatial-plaquette operator (vacuum subtracted).
2++ : GEVP on the E++ operator (sum over its 2 components).
sigma: V(R) = ln[W(R,T)/W(R,T+1)] at T = 2 -> 3 (smeared spatial links), fit V0 + sigma R - e/R on R = 2..Rmax.
Masses from effective masses at t = 1 -> 2 (lattice units), also t = 0 -> 1 reported."""
import glob, json, os, sys
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import curve_fit

def corr(ops, T):
    # ops: (N, nlev, T) ; returns C(t)[i,j] averaged over sources and configs (per config array returned)
    o = ops - ops.mean(axis=(0, 2), keepdims=True)
    N, n, _ = o.shape
    C = np.zeros((N, T // 2 + 1, n, n))
    for t in range(T // 2 + 1):
        C[:, t] = np.einsum('kit,kjt->kij', o, np.roll(o, -t, axis=2)) / T
    return C

def gevp_mass(Cm, t0=0, ts=(1, 2)):
    out = []
    for t in ts:
        w0 = eigh(Cm[t], Cm[t0], eigvals_only=True)
        w1 = eigh(Cm[t + 1], Cm[t0], eigvals_only=True) if t + 1 < len(Cm) else None
        out.append(w0)
    # lowest-state effective mass between t and t+1 from the largest generalized eigenvalue
    lam = [eigh(Cm[t], Cm[t0], eigvals_only=True).max() for t in range(len(Cm))]
    lam = np.array(lam)
    with np.errstate(all="ignore"):
        meff = np.log(lam[:-1] / lam[1:])
    return meff

def potential(W, T0=2):
    return np.log(W[:, T0 - 1] / W[:, T0])

def fit_sigma(V, Rmin=2):
    R = np.arange(1, len(V) + 1)
    m = R >= Rmin
    f = lambda r, v0, s, e: v0 + s * r - e / r
    p, _ = curve_fit(f, R[m], V[m], p0=(0.5, 0.1, 0.25), maxfev=20000)
    return p

def jack(fn, data_bins):
    nb = len(data_bins[0])
    full = fn(*[d.mean(axis=0) for d in data_bins])
    js = []
    for b in range(nb):
        js.append(fn(*[np.delete(d, b, axis=0).mean(axis=0) for d in data_bins]))
    js = np.array(js)
    err = np.sqrt((nb - 1) * np.mean((js - js.mean(axis=0)) ** 2, axis=0))
    return full, err

def analyze(f, nbins=20, skip=0, T0=2):
    z = np.load(f)
    ops, W = z["ops"][skip:], z["W"][skip:]
    T = ops.shape[-1]; N = len(ops)
    A1 = ops[:, :, 0, :]                     # (N, nlev, T)
    E = ops[:, :, 1:, :]                     # (N, nlev, 2, T)
    CA = corr(A1, T)
    CE = corr(E[:, :, 0, :], T) + corr(E[:, :, 1, :], T)
    nb = nbins; bs = N // nb
    bin_ = lambda x: x[:nb * bs].reshape((nb, bs) + x.shape[1:]).mean(axis=1)
    CAb, CEb, Wb = bin_(CA), bin_(CE), bin_(W)
    mA, dmA = jack(lambda c: gevp_mass(c), [CAb])
    mE, dmE = jack(lambda c: gevp_mass(c), [CEb])
    V, dV = jack(lambda w: potential(w, T0), [Wb])
    sig, dsig = jack(lambda w: fit_sigma(potential(w, T0)), [Wb])
    # ratio with correlated jackknife: m(t=1->2)/sqrt(sigma)
    def ratio(c, w, t=1):
        return gevp_mass(c)[t] / np.sqrt(fit_sigma(potential(w, T0))[1])
    rA, drA = jack(lambda c, w: np.array([ratio(c, w, 0), ratio(c, w, 1)]), [CAb, Wb])
    rE, drE = jack(lambda c, w: np.array([ratio(c, w, 0), ratio(c, w, 1)]), [CEb, Wb])
    return dict(file=os.path.basename(f), T0=T0, N=int(N), beta=float(z["beta"]), cA=float(z["cA"]), L=int(z["L"]), T=int(z["T"]),
                plaq=float(np.mean(z["plaq"])), acc=float(z["acc"]),
                a_sqrt_sigma=float(np.sqrt(sig[1])), d_a_sqrt_sigma=float(dsig[1] / (2 * np.sqrt(sig[1]))),
                L_sqrt_sigma=float(z["L"] * np.sqrt(sig[1])),
                am0_t01=float(mA[0]), dam0_t01=float(dmA[0]), am0_t12=float(mA[1]), dam0_t12=float(dmA[1]),
                am2_t01=float(mE[0]), dam2_t01=float(dmE[0]), am2_t12=float(mE[1]), dam2_t12=float(dmE[1]),
                m0_over_sqrt_sigma=[float(rA[0]), float(drA[0]), float(rA[1]), float(drA[1])],
                m2_over_sqrt_sigma=[float(rE[0]), float(drE[0]), float(rE[1]), float(drE[1])],
                V=[float(x) for x in V], dV=[float(x) for x in dV])

if __name__ == "__main__":
    res = []
    for f, T0 in [(f, T0) for T0 in (2, 3) for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "*.npz")))]:
        try:
            r = analyze(f, T0=T0); res.append(r)
            print("T0=%d" % T0, end=" ")
            print("%-6s beta=%.3f cA=%+.3f N=%4d plaq=%.4f a*sqrt(s)=%.4f(%d) L*sqrt(s)=%.2f am0[0-1]=%.3f(%d) am0[1-2]=%.3f(%d) m0/sqrt(s)[1-2]=%.2f(%d) am2[1-2]=%.3f(%d) m2/sqrt(s)[1-2]=%.2f(%d)" % (
                r["file"], r["beta"], r["cA"], r["N"], r["plaq"], r["a_sqrt_sigma"], round(1e4 * r["d_a_sqrt_sigma"]), r["L_sqrt_sigma"],
                r["am0_t01"], round(1e3 * r["dam0_t01"]), r["am0_t12"], round(1e3 * r["dam0_t12"]),
                r["m0_over_sqrt_sigma"][2], round(100 * r["m0_over_sqrt_sigma"][3]), r["am2_t12"], round(1e3 * r["dam2_t12"]),
                r["m2_over_sqrt_sigma"][2], round(100 * r["m2_over_sqrt_sigma"][3])))
        except Exception as e:
            print(f, "ERR", e)
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_su2.json"), "w"), indent=1)
