"""Fair control for the nearest-zero distance: same scaled Dirac levels, shifted by random global offsets.
If the unshifted levels sit on zeros, their distance should be far below the shifted ones."""
import json, sys
import numpy as np
sys.path.insert(0, '.')
from hp_test import dirac_analysis
z = np.loadtxt('zeros1.txt')[:5000]
rng = np.random.default_rng(7)
def mean_nn(pts):
    j = np.clip(np.searchsorted(z, pts), 1, z.size - 1)
    return float(np.mean(np.minimum(np.abs(pts - z[j-1]), np.abs(pts - z[j]))))
out = {}
for Nu, Nv in ((80, 128), (96, 192)):
    _, full = dirac_analysis(Nu, Nv)
    N = min(full.size, z.size); x = full[:N] * (z[N-1] / full[N-1])
    x = x[(x > z[0] + 3) & (x < z[N-1] - 3)]
    base = mean_nn(x)
    sh = np.array([mean_nn(x + d) for d in rng.uniform(-3, 3, 400)])
    out[f"{Nu}x{Nv}"] = {"n": int(x.size), "unshifted": base, "shifted_mean": float(sh.mean()), "shifted_sd": float(sh.std()),
                         "fraction_of_shifts_closer": float(np.mean(sh <= base))}
print(json.dumps(out, indent=1)); json.dump(out, open('shift_control.json', 'w'), indent=1)
