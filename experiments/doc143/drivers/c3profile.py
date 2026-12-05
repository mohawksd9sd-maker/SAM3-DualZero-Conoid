import sys, json, math, numpy as np
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
out={}
for C,Ns,fn in ((60,240,'shots_C60_N240_o7_DOP853_0.02,0.04.json'),(110,400,'shots_C110_N400_o7_DOP853_0.02,0.04.json')):
    b=R.get_basis(C,Ns); f2=FL.Flow2(b); d=json.load(open(fn))
    for key in ('a1=+1,d0=0.02,DOP853',):
        cm=d[key]['common']; rows=[]
        for i in range(0,len(cm['tau']),3):
            tau=cm['tau'][i]; Y=np.array(cm['Y'][i]); dg=f2.diagnostics(Y)
            rows.append(dict(t=math.exp(tau), c3=R.c3_check(f2,Y,tau), compat=dg['compat_wedge'], nr=[dg['norm_ratio_min'],dg['norm_ratio_max']]))
            print(C,key,'t=%.3f c3=%.2e compat=%.2e'%(rows[-1]['t'],rows[-1]['c3'],rows[-1]['compat']),flush=True)
        out[f'C{C}_{key}']=rows
json.dump(out,open('c3profile.json','w'))
