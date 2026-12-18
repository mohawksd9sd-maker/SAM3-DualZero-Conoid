import numpy as np, sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lean3 import *
import taylor137d as TX
f0,D1,H=TX.derivs_exact(PHI0)
out={'phi0':float(np.linalg.norm(PHI0)),'Theta0':float(np.linalg.norm(f0)),'D1_op':float(np.linalg.norm(D1,2))}
rng=np.random.default_rng(1); best=0
def hq(u): return np.einsum('kab,a,b->k',H,u,u)
for t in range(1500):
    u=rng.standard_normal(35);u/=np.linalg.norm(u)
    for it in range(30):
        v=hq(u); w=np.einsum('kab,k,b->a',H,v,u)
        if np.linalg.norm(w)==0: break
        u=w/np.linalg.norm(w)
    best=max(best,float(np.linalg.norm(hq(u))))
out['H_quad_sup']=best; out['H_frob']=float(np.linalg.norm(H))
ser=lambda phi: TX.series(phi,np.zeros(35),0)[0]
out['Q_ratio']={}
for rho in (0.05,0.1,0.2,0.3):
    m=0
    for t in range(300):
        u=rng.standard_normal(35);u*=rho/np.linalg.norm(u)
        q=ser(PHI0+u)-f0-D1@u; m=max(m,float(np.linalg.norm(q)/rho**2))
    out['Q_ratio'][str(rho)]=m
print(json.dumps(out))
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','results','hessian_const.json'),'w'),indent=1)
