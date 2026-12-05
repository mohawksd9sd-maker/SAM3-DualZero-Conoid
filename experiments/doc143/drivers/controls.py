# doc143 controls in the sigma-form (Flow2): BS with two integrators, C3 on BS, must-fail (a),(b). originator: Shawn Dykes
import sys, json, time, math
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL, prod143 as P
C=int(sys.argv[1]); Ns=int(sys.argv[2]); t0=time.time()
b=R.get_basis(C,Ns); f2=FL.Flow2(b); out=dict(C=C,Ns=Ns,form='sigma (Flow2)')
out['BS']=[R.bs_control(f2,'DOP853',1e-11), R.bs_control(FL.Flow2(b),'Radau',1e-10)]; print('BS',out['BS'],flush=True)
out['c3_BS_t1']=R.c3_check(f2,R.bs_state(f2,1.0)[0],0.0); out['c3_cone']=R.c3_check(f2,R.star(f2),0.0)
print('c3',out['c3_BS_t1'],out['c3_cone'],flush=True)
out['must_fail']=P.must_fail(FL.Flow2(b),None); print('must_fail',json.dumps(out['must_fail'],default=str),flush=True)
out['secs']=round(time.time()-t0,1)
json.dump(out,open(f'/workspace/sam3-143-scratch/controls_C{C}_N{Ns}.json','w'),default=str)
