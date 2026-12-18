
import json, glob, os, numpy as np
R=r'<STARK-work-folder>\results'
S={}
big=[json.load(open(f)) | {'lab':os.path.basename(f)} for f in sorted(glob.glob(R+r'\seed_big\*.json'))]
S['seed_big']=dict(n=len(big), all_ok=all(b['all_as_predicted'] for b in big), nonzero=[b['lab'] for b in big if any(v['excess'] or v['jump'] for v in b['rates'].values())],
  max_inv=max(b['inv_err'] for b in big), max_N2=max(b['N2_residual'] for b in big), secs=sum(b['secs'] for b in big),
  rows=[(b['lab'][7:-5],b['dim'],b['low_dim'],b['homs_numeric'],b['generic_kernel'],b['generic_rankY'],b['inv_err'],b['secs']) for b in big])
ext=[(os.path.basename(f), json.load(open(f))) for f in sorted(glob.glob(R+r'\seed_ext_j7_8\*.json'))]
withf=[(n,e) for n,e in ext if 'rates' in e]; nof=[n for n,e in ext if 'rates' not in e]
S['seed_ext']=dict(n=len(ext), with_forms=len(withf), no_forms=len(nof), all_ok=all(e['all_as_predicted'] for n,e in ext), nonzero=[(n,{k:(v['excess'],v['jump']) for k,v in e['rates'].items() if v['excess'] or v['jump']}) for n,e in withf if any(v['excess'] or v['jump'] for v in e['rates'].values())],
  max_inv=max(e['inv_err'] for n,e in withf), max_N2=max(e['N2_residual'] for n,e in withf), max_dim=max(e['dim'] for n,e in withf), secs=sum(e['secs'] for n,e in withf), match_all=all(e['homs_match'] for n,e in withf), all_Hii=all(v['H_ii'] and not v['grey'] for n,e in withf for v in e['rates'].values()),
  rates_checked=len(withf)*8, no_forms_list=nof)
a=json.load(open(R+r'\tj_analysis_stark_j60.json')); d=json.load(open(R+r'\tj_norms_stark_j60.json'))
rows=a['rows']; js=sorted(int(j) for j in rows)
rat=[rows[str(j)]['normT_x_dist_over_j'] if str(j) in rows else rows[j]['normT_x_dist_over_j'] for j in js] if False else [rows[j]['normT_x_dist_over_j'] if j in rows else rows[str(j)]['normT_x_dist_over_j'] for j in js]
g=lambda j,k:(rows[j] if j in rows else rows[str(j)])[k]
S['tj']={k:a[k] for k in a if k.startswith('fit') or k.endswith('range') or k.startswith('max_')}
S['tj']['ratio_range_j41_60']=[min(g(j,'normT_x_dist_over_j') for j in range(41,61)),max(g(j,'normT_x_dist_over_j') for j in range(41,61))]
S['tj']['ratio_range_j2_40']=[min(g(j,'normT_x_dist_over_j') for j in range(2,41)),max(g(j,'normT_x_dist_over_j') for j in range(2,41))]
S['tj']['share_range_all']=[min(g(j,'share_median_nearest') for j in js),max(g(j,'share_median_nearest') for j in js)]
S['tj']['share_mean_all']=float(np.mean([g(j,'share_median_nearest') for j in js]))
S['tj']['gain_over_normT_nearest']=[min(g(j,'gain_median_nearest')/g(j,'max_normT') for j in js),max(g(j,'gain_median_nearest')/g(j,'max_normT') for j in js)]
x=np.log(np.array(js,float)); y=np.log([g(j,'max_normT') for j in js])
S['tj']['fit_j41_60_slope_maxT']=float(np.polyfit(x[39:],y[39:],1)[0]); 
# upper envelope: running max of normT*dist over j; fit of envelope ~ j^p
env=np.array([g(j,'max_normT') for j in js]); 
S['tj']['max_normT_by_j_decade']={'2-10':float(env[:9].max()),'11-20':float(env[9:19].max()),'21-30':float(env[19:29].max()),'31-40':float(env[29:39].max()),'41-50':float(env[39:49].max()),'51-60':float(env[49:].max())}
S['tj']['max_normT_over_j_decade']={'2-10':float((env[:9]/np.array(js[:9])).max()),'51-60':float((env[49:]/np.array(js[49:])).max())}
S['tj']['rows_j41_60']=[(j,g(j,'argmax_a'),round(g(j,'dist'),4),round(g(j,'max_normT'),2),round(g(j,'normT_x_dist_over_j'),3),round(g(j,'share_median_nearest'),3)) for j in range(41,61)]
S['tj']['inv_err_a_ge_100_max']=max(v['inv_err'] for k,v in d['sectors'].items()); S['tj']['inv_err_by_a']={k:d['sectors'][k]['inv_err'] for k in ('40','60','80','100','120')}
S['tj']['n_sectors']=len(d['sectors'])
print(json.dumps(S,indent=1,default=str))
json.dump(S,open(R+r'\summary_stark.json','w'),indent=1,default=str)
