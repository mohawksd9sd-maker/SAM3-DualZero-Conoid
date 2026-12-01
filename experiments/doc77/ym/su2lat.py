"""Doc 77 item 3: SU(2) Euclidean lattice Yang-Mills, numpy, with and without a Dual-Zero (DZ) plaquette deformation.
Idea and question: Shawn Dykes.  Code: Grok Bot.  Strictly a small-scale numerical check, NOT a proof of anything.

Action per plaquette:  S_p = beta*(1 - tr_F U_p/2) - beta*cA*(tr_A U_p/3 - 1),  tr_A U = (tr_F U)^2 - 1  (SU(2)).
  cA = 0           -> Wilson.
  cA = eps(3)/eps(2) = -4/27 = -0.148  -> 'DZ' deformation [C]: the Dual-Zero weights eps(n)=w0(-1)^n n^-n applied to the
     plaquette's representation (dimension n) ladder; n=1 (singlet = 'absolute zero' level) is a c-number and drops out,
     n=2 is absorbed in beta, n=3 (adjoint) is the first physical term; n>=4 terms are < 2e-3 of n=2 and dropped.
  cA = -0.5        -> exaggerated DZ-like deformation, to make any regulator effect visible at finite spacing.
Update: fundamental heat bath (Kennedy-Pendleton) + over-relaxation; the adjoint part by a Metropolis accept/reject
(exact detailed balance for the full action).  Links are quaternions (a0,a1,a2,a3), U = a0 + i a.sigma.
Measurements per config: plaquette; APE-smeared spatial plaquette sums per timeslice (0++ (A1++) and 2++ (E++) ops,
3 smearing levels); Wilson loops W(R,T) with smeared spatial links.
"""
import numpy as np, sys, json, time, os

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3,
                     a0*b1 + b0*a1 - (a2*b3 - a3*b2),
                     a0*b2 + b0*a2 - (a3*b1 - a1*b3),
                     a0*b3 + b0*a3 - (a1*b2 - a2*b1)], axis=-1)

def qdag(a):
    return a * np.array([1., -1., -1., -1.])

def sh(x, mu, s):  # field at x + s*mu  (axes 0..3 of x are lattice axes)
    return np.roll(x, -s, axis=mu)

class Lattice:
    def __init__(self, L, T, beta, cA=0.0, seed=1):
        self.shape = (T, L, L, L)  # axis 0 = time
        self.beta, self.cA = beta, cA
        self.rng = np.random.default_rng(seed)
        U = np.zeros((4,) + self.shape + (4,)); U[..., 0] = 1.0
        self.U = U
        t, x, y, z = np.indices(self.shape)
        self.par = (t + x + y + z) % 2
        self.acc = [0, 0]

    def staples(self, mu):
        """list of 6 individual staples S_i with plaquette = U_mu(x) S_i(x)."""
        U = self.U; out = []
        for nu in range(4):
            if nu == mu: continue
            a = qmul(qmul(sh(U[nu], mu, 1), qdag(sh(U[mu], nu, 1))), qdag(U[nu]))
            Unm = sh(U[nu], nu, -1)
            b = qmul(qmul(qdag(sh(Unm, mu, 1)), qdag(sh(U[mu], nu, -1))), Unm)
            out += [a, b]
        return out

    def _kp(self, bk):
        """sample a0 with density ~ sqrt(1-a0^2) exp(bk a0) (Kennedy-Pendleton), vectorized."""
        n = bk.size; res = np.empty(n); todo = np.arange(n)
        while todo.size:
            b = bk[todo]
            r1, r2, r3, r4 = (1 - self.rng.random((4, todo.size)))
            lam2 = -(np.log(r1) + np.cos(2*np.pi*r2)**2 * np.log(r3)) / (2*b)
            ok = r4**2 <= 1 - lam2
            res[todo[ok]] = 1 - 2*lam2[ok]; todo = todo[~ok]
        return res

    def _sadj(self, Ulink, stl):
        # adjoint part of local action: -beta*cA/3 * sum_p ((trU_p)^2 - 1)
        s = 0.0
        for S in stl:
            tr = 2*np.sum(Ulink*qdag(S)*np.array([1., -1, -1, -1]), axis=-1)  # tr(U S) = 2*Re part of product
            s = s + tr*tr
        return -self.beta*self.cA/3.0*s

    def update(self, n_or=3):
        for kind in ['hb'] + ['or']*n_or:
            for mu in range(4):
                for p in (0, 1):
                    stl = self.staples(mu)
                    A = sum(stl); k = np.sqrt(np.sum(A*A, axis=-1)); W = A / k[..., None]
                    m = self.par == p
                    Uold = self.U[mu][m]
                    if kind == 'hb':
                        bk = self.beta*k[m]
                        a0 = self._kp(bk)
                        v = self.rng.normal(size=(a0.size, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
                        X = np.concatenate([a0[:, None], np.sqrt(np.maximum(1-a0*a0, 0))[:, None]*v], axis=1)
                        Unew = qmul(X, qdag(W[m]))
                    else:
                        Wd = qdag(W[m]); Unew = qmul(qmul(Wd, qdag(Uold)), Wd)
                    if self.cA != 0.0:
                        sl = [S[m] for S in stl]
                        dS = self._sadj(Unew, sl) - self._sadj(Uold, sl)
                        acc = self.rng.random(dS.size) < np.exp(-np.minimum(dS, 50))
                        acc |= dS <= 0
                        Unew = np.where(acc[:, None], Unew, Uold)
                        self.acc[0] += acc.sum(); self.acc[1] += acc.size
                    Unew /= np.linalg.norm(Unew, axis=-1)[..., None]
                    self.U[mu][m] = Unew

    # ---------- measurements ----------
    def plaq(self, U, mu, nu):
        return qmul(qmul(U[mu], sh(U[nu], mu, 1)), qmul(qdag(sh(U[mu], nu, 1)), qdag(U[nu])))[..., 0]  # tr/2

    def avg_plaq(self):
        U = self.U
        return np.mean([self.plaq(U, m, n).mean() for m in range(4) for n in range(m+1, 4)])

    def ape(self, U, n, alpha=0.5):
        V = U.copy()
        for _ in range(n):
            new = V.copy()
            for i in (1, 2, 3):
                st = 0
                for j in (1, 2, 3):
                    if j == i: continue
                    st = st + qmul(qmul(V[j], sh(V[i], j, 1)), qdag(sh(V[j], i, 1)))
                    Vjm = sh(V[j], j, -1)
                    st = st + qmul(qmul(qdag(Vjm), sh(V[i], j, -1)), sh(Vjm, i, 1))
                x = (1-alpha)*V[i] + alpha/4.0*st
                new[i] = x / np.linalg.norm(x, axis=-1)[..., None]
            V = new
        return V

    def measure(self, levels=(2, 6, 14), Rmax=None, Tmax=6, wl_level=14):
        U = self.U; T = self.shape[0]; L = self.shape[1]
        Rmax = Rmax or L//2
        ops = []
        V = U.copy(); done = 0; Vw = None
        for lev in levels:
            V = self.ape(V, lev - done); done = lev
            pxy = self.plaq(V, 1, 2).sum(axis=(1, 2, 3)); pxz = self.plaq(V, 1, 3).sum(axis=(1, 2, 3)); pyz = self.plaq(V, 2, 3).sum(axis=(1, 2, 3))
            ops.append([pxy + pxz + pyz, pxy - pxz, pxy + pxz - 2*pyz])  # A1++, two E++ components
            if lev == wl_level: Vw = V
        if Vw is None: Vw = V
        # Wilson loops: spatial lines of length R (smeared), temporal lines (unsmeared) of length T
        W = np.zeros((Rmax, Tmax))
        Ut = U[0]
        tl = [None]; cur = Ut.copy()
        for t in range(1, Tmax+1):
            tl.append(cur); cur = qmul(cur, sh(Ut, 0, t))
        for i in (1, 2, 3):
            line = Vw[i].copy()
            for R in range(1, Rmax+1):
                for t in range(1, Tmax+1):
                    # W = S(x) Tl(x+R) S(x+t)^dag Tl(x)^dag
                    a = qmul(line, sh(tl[t], i, R)); b = qmul(qdag(sh(line, 0, t)), qdag(tl[t]))
                    W[R-1, t-1] += np.sum(a*qdag(b)*np.array([1., -1, -1, -1]), axis=-1).mean() / 3.0
                line = qmul(line, sh(Vw[i], i, R))
        return dict(plaq=self.avg_plaq(), ops=np.array(ops), W=W)


def run(L, T, beta, cA, ntherm, nmeas, seed, out):
    lat = Lattice(L, T, beta, cA, seed)
    t0 = time.time()
    for i in range(ntherm):
        lat.update()
    meas = []
    for i in range(nmeas):
        lat.update()
        meas.append(lat.measure())
        if i % 50 == 0:
            np.savez(out, plaq=[m['plaq'] for m in meas], ops=np.array([m['ops'] for m in meas]),
                     W=np.array([m['W'] for m in meas]), L=L, T=T, beta=beta, cA=cA,
                     acc=lat.acc[0]/max(lat.acc[1], 1), elapsed=time.time()-t0)
            print(out, i, round(meas[-1]['plaq'], 5), round(time.time()-t0), flush=True)
    np.savez(out, plaq=[m['plaq'] for m in meas], ops=np.array([m['ops'] for m in meas]),
             W=np.array([m['W'] for m in meas]), L=L, T=T, beta=beta, cA=cA,
             acc=lat.acc[0]/max(lat.acc[1], 1), elapsed=time.time()-t0, done=True)


if __name__ == "__main__":
    L, T, beta, cA, ntherm, nmeas, seed, out = sys.argv[1:]
    run(int(L), int(T), float(beta), float(cA), int(ntherm), int(nmeas), int(seed), out)
