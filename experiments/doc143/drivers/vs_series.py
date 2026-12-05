import sys, json, math, pickle, numpy as np
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
out={}
for C,Ns,fn in ((60,240,'shots_C60_N240_o7_DOP853_0.02,0.04.json'),(110,400,'shots_C110_N400_o7_DOP853_0.02,0.04.json')):
    X,rl=pickle.load(open(f'serieslog_C{C}_N{Ns}_o7.pkl','rb')); J=X[0].shape[0]-1
    def val(dl,order):
        l=math.log(abs(dl)); return sum((dl**k)*sum(X[k][j]*l**j for j in range(J+1)) for k in range(order+1))
    d=json.load(open(fn))
    import glob
    for g in glob.glob(f'shots_C{C}_N{Ns}_a-1.json'): d.update(json.load(open(g)))
    for key in ('a1=+1,d0=0.02,DOP853','a1=-1,d0=0.02,DOP853'):
        a1=int(key[3:5]); cm=d[key]['common']; rows=[]
        for i in range(0,len(cm['tau']),3):
            t=math.exp(cm['tau'][i]); Y=np.array(cm['Y'][i]); dev=np.linalg.norm(Y-X[0][0])
            r=dict(t=t, dev=dev, **{f'o{o}':float(np.linalg.norm(Y-val(a1*t,o))/dev) for o in (1,3,7)})
            rows.append(r); print(C,key[:5],'t=%.3f dev=%.3g rel err vs series o1 %.2e o3 %.2e o7 %.2e'%(t,dev,r['o1'],r['o3'],r['o7']))
        out[f'C{C}_{key}']=rows
json.dump(out,open('vs_series.json','w'))
