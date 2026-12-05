# like shots.py but takes explicit a1 list and output tag; diag_full guarded
import sys, json, time, numpy as np, pickle, math
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
C=int(sys.argv[1]); Ns=int(sys.argv[2]); order=int(sys.argv[3]); meths=sys.argv[4].split(','); d0s=[float(x) for x in sys.argv[5].split(',')]
a1s=[int(x) for x in sys.argv[6].split(',')]; tag=sys.argv[7]
b=R.get_basis(C,Ns)
X,rl=pickle.load(open(f'/workspace/sam3-143-scratch/serieslog_C{C}_N{Ns}_o{order}.pkl','rb'))
J=X[0].shape[0]-1
def val(dl):
    l=math.log(abs(dl)); return sum((dl**k)*sum(X[k][j]*l**j for j in range(J+1)) for k in range(order+1))
out={}
fn=f'/workspace/sam3-143-scratch/shots_{tag}.json'
for meth in meths:
  for a1 in a1s:
    for d0 in d0s:
        f2=FL.Flow2(b); rt=1e-10 if meth=='DOP853' else 1e-9
        sol,diags,end=R.shoot_from(f2,val(a1*d0),math.log(d0),meth,rt,math.log(50),ndiag=50)
        key=f'a1={a1:+d},d0={d0},{meth}'
        te=end['tau_end']
        try: end['diag_at_end']=R.diag_full(f2, sol.sol(te), te)
        except Exception as e: end['diag_at_end']=str(e)
        taus=[sol.t[0], sol.t[len(sol.t)//2], te]
        c3={}
        for tt in taus:
            try: c3[f'{math.exp(tt):.4g}']=R.c3_check(f2, sol.sol(tt), tt)
            except Exception as e: c3[f'{math.exp(tt):.4g}']=str(e)
        grid=np.linspace(math.log(0.05), te, 30)
        out[key]=dict(end=end, c3=c3, diags=diags, common=dict(tau=grid.tolist(), Y=[sol.sol(g).tolist() for g in grid]))
        print(key, json.dumps(end, default=str), 'c3', c3, flush=True)
        json.dump(out, open(fn,'w'), default=str)
