# doc143 C<=170 chunk 1 only: linear spectrum at the cone (saved). originator: Shawn Dykes
import sys, json, time, numpy as np
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
t0=time.time(); b=R.get_basis(170,600); f2=FL.Flow2(b)
out={'basis_sizes':{k:b.deg[k]['n'] for k in b.deg}}
M=f2.DF(); sp,off=R.spectrum2(f2,M); out.update(offblock=off, positive_rates={k:[x for x in v['closed_subspace'] if x>0] for k,v in sp.items()}, secs=time.time()-t0)
json.dump(out,open('c170_spectrum.json','w')); print(json.dumps(out),flush=True)
