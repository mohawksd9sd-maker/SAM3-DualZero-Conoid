"""Doc 145 addendum: build irreps (9,9), (10,10) with irrbig145 into the work dir (format of stageB145.irr). Originator: Shawn Dykes."""
import sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import irrbig145 as IB, stageB145 as B
for j in (9, 10):
    fn = B.pk(f"irr_{j}_{j}.pkl")
    if os.path.exists(fn): B.log(f"level5 build ({j},{j}): exists"); continue
    t0 = time.time(); V, b, d, N, cas, cerr = IB.build(j, fn)
    B.log(f"level5 build ({j},{j}): dim {V['dim']} casimir {cas:.10f} (formula {4*j*j+8*j}) scalar err {cerr:.1e} homT {[len(b[k]) for k in range(6)]} "
          f"d^2 {max(float(abs(d[k+1] @ d[k]).max()) for k in range(4)):.1e} U(2)-inv {N.shape[1]} ({time.time()-t0:.0f}s)")
