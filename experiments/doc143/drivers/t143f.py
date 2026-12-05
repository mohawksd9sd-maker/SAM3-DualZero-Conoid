import sys, json, time, numpy as np, pickle, math
sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R, flow143 as FL
C=int(sys.argv[1]); Ns=int(sys.argv[2]); order=int(sys.argv[3])
b=R.get_basis(C,Ns); f2=FL.Flow2(b)
Xs,rec,M,sp=pickle.load(open(f'/workspace/sam3-143-scratch/series2_C{C}_N{Ns}.pkl','rb'))
t=time.time(); X,rl,val=R.series_log(f2,M,Xs[1],order=order)
print(json.dumps(rl), time.time()-t, flush=True)
pickle.dump((X,rl),open(f'/workspace/sam3-143-scratch/serieslog_C{C}_N{Ns}_o{order}.pkl','wb'))
