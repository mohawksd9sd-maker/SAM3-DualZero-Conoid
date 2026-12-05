import sys, json, time, numpy as np, pickle, math
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
C=int(sys.argv[1]); Ns=int(sys.argv[2])
b=R.get_basis(C,Ns); f2=FL.Flow2(b)
M=f2.DF(); sp,off=R.spectrum2(f2,M); print('offblock',off)
for k,v in sp.items(): print(k, [x for x in v['closed_subspace']], v['invariance'])
Xs,rec=R.series(f2,M); print(json.dumps(rec), flush=True)
pickle.dump((Xs,rec,M,sp),open(f'/workspace/sam3-143-scratch/series2_C{C}_N{Ns}.pkl','wb'))
for meth,rt in (('DOP853',1e-11),):
    t=time.time(); print(R.bs_control(f2,meth,rt), time.time()-t, flush=True)
for a1 in (1,-1):
    sol,diags,end=R.shoot(f2,Xs,a1,0.02,'DOP853',1e-10,math.log(50),ndiag=40)
    print('a1',a1,json.dumps(end))
    for d in diags[::4]+[diags[-1]]:
        print('  t=%.3g |X-X*|=%.3g speed=%.3g lam_max=%.3g cond=%.3g da=%.1e ds=%.1e compat=%.1e nr=[%.4g,%.4g] circ=[%.3g,%.3g] geig=[%.3g,%.3g]'%(d['t'],d['dist_cone'],d['speed'],d['lam_max'],d['cond_max'],d['da_rel'],d['ds_rel'],d['compat_wedge'],d['norm_ratio_min'],d['norm_ratio_max'],d['circle_scaled_min'],d['circle_scaled_max'],d['metric_eig_min'],d['metric_eig_max']), flush=True)
