"""Doc 85 (2): LO Drell-Yan stau_R pair production pp -> gamma*/Z -> stau stau*, written here (no generator).
sigma_hat = (1/3 colour) sum_h |A_h|^2 s beta^3 / (96 pi),  A_h = e^2 Q_q Q_st / s + g_q^h g_st / (s - MZ^2 + i MZ GZ),
g_f = e/(sW cW) (T3 - Q sW^2).  The same amplitudes with a massless fermion pair (sum_hh' |A|^2 s/(48 pi)/3) are used to
validate the PDF convolution against the measured Z cross section.  PDFs: CT14lo (LHAPDF grid) [I, external].
Framework/questions: Shawn Dykes."""
import math
import numpy as np
from parton import mkPDF
PDF = mkPDF("CT14lo", 0, pdfdir="/workspace/pdfsets")
ALPHA = 1 / 128.0                       # alpha(M_Z) [I]
SW2 = 0.2312; MZ, GZ = 91.1876, 2.4952   # [I] PDG
E2 = 4 * math.pi * ALPHA
GZC = math.sqrt(E2) / math.sqrt(SW2 * (1 - SW2))
QUARKS = {1: (-1 / 3, -0.5), 2: (2 / 3, 0.5), 3: (-1 / 3, -0.5), 4: (2 / 3, 0.5), 5: (-1 / 3, -0.5)}  # d u s c b: Q, T3_L


def gz(T3, Q):
    return GZC * (T3 - Q * SW2)


def amp(s, Qq, gq, Qf, gf):
    return E2 * Qq * Qf / s + gq * gf / complex(s - MZ * MZ, MZ * GZ)


def shat_stau(s, m, Qq, T3q):
    if s <= 4 * m * m:
        return 0.0
    b = math.sqrt(1 - 4 * m * m / s)
    gst = gz(0.0, -1.0)                 # stau_R: T3 = 0, Q = -1 (stau_1 ~ stau_R, doc 75/77 mixing |theta| <= 0.022)
    tot = sum(abs(amp(s, Qq, gq, -1.0, gst)) ** 2 for gq in (gz(T3q, Qq), gz(0.0, Qq)))
    return tot * s * b ** 3 / (96 * math.pi) / 3


def shat_ll(s, Qq, T3q):
    tot = sum(abs(amp(s, Qq, gq, -1.0, gl)) ** 2 for gq in (gz(T3q, Qq), gz(0.0, Qq)) for gl in (gz(-0.5, -1.0), gz(0.0, -1.0)))
    return tot * s / (48 * math.pi) / 3


def hadronic(sqrt_s, shat_fn, mmin, mmax, mu_fn, n_m=60, n_y=40):
    S = sqrt_s ** 2
    ms = np.geomspace(mmin, mmax, n_m)
    tot = 0.0
    vals = []
    for M in ms:
        tau = M * M / S
        if tau >= 1:
            vals.append(0.0); continue
        ymax = -0.5 * math.log(tau)
        ys = np.linspace(-ymax, ymax, n_y)
        mu = mu_fn(M)
        x1, x2 = math.sqrt(tau) * np.exp(ys), math.sqrt(tau) * np.exp(-ys)
        ok = (x1 < 1) & (x2 < 1)
        x1, x2 = np.where(ok, x1, 0.5), np.where(ok, x2, 0.5)
        Q = np.full_like(ys, mu)
        f = lambda pid, x: PDF.xfxQ(pid, x, Q, grid=False) / x
        lum = np.zeros_like(ys)
        for q, (Qq, T3q) in QUARKS.items():
            L = f(q, x1) * f(-q, x2) + f(-q, x1) * f(q, x2)
            lum += L * shat_fn(M * M, Qq, T3q)
        lum = np.where(ok, lum, 0.0)
        # d sigma / dM = 2M/S * int dy L sigma_hat
        vals.append(2 * M / S * np.trapezoid(lum, ys))
    return float(np.trapezoid(vals, ms))


GEV2_TO_FB = 0.3894e12   # (hbar c)^2 = 0.3894 mb GeV^2


def sigma_stau_fb(m, sqrt_s):
    fn = lambda s, Qq, T3q: shat_stau(s, m, Qq, T3q)
    return hadronic(sqrt_s, fn, 2 * m * 1.0001, min(sqrt_s * 0.999, 2 * m + 6000.0), lambda M: M) * GEV2_TO_FB


def sigma_z_ll_nb(sqrt_s=13000.0):
    return hadronic(sqrt_s, shat_ll, 66.0, 116.0, lambda M: M, n_m=200) * GEV2_TO_FB / 1e6
