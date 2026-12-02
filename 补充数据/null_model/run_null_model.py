from pathlib import Path
from itertools import permutations,combinations
import hashlib,json,math,sys,time,platform
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding='utf-8')
OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
FILES={'composition':'data/interim/formula_herb_master.csv','edges':'results/tables/herb_covid_target_matches_evidence_graded.csv','annotation':'data/processed/target_function_annotation_reviewed.csv','original_profile':'results/tables/figure8_formula_functional_profile.csv'}
F=['LHQW','QFPD','JHQG','SFJD','XFBD','HSBD'];C=['PSH','BIR','IV'];N=100000
def read(k):return pd.read_csv(ROOT/FILES[k])
def truth(v):return str(v).lower() in ['true','1','yes']
f,m,a,original=[read(k) for k in FILES]
assert not a.target_symbol.duplicated().any()
assert set(zip(m.formula_id,m.herb))<=set(zip(f.formula_id,f.standardized_herb_id))
assert m.groupby(['herb','formula_id']).target_symbol.apply(lambda x:tuple(sorted(set(x)))).groupby('herb').nunique().eq(1).all()
for c in C:a[c]=a[c].map(truth)
assert a[C].sum().tolist()==[109,76,25]
h=sorted(m.herb.unique());genes=sorted(m.target_symbol.unique());hi={s:i for i,s in enumerate(h)};gi={s:i for i,s in enumerate(genes)}
assert len(genes)==140 and len(h)==36
ep=m[['herb','target_symbol']].drop_duplicates()
assert len(ep)==418
B=np.zeros((36,140),dtype=np.int16)
for row in ep.itertuples():B[hi[row.herb],gi[row.target_symbol]]=1
L=a.set_index('target_symbol').loc[genes,C].to_numpy(dtype=np.int16)
HL=(B@L>0).astype(np.int16);degree=B.sum(1)
X=np.array([[int(s in set(m.loc[m.formula_id==fid,'herb'])) for s in h] for fid in F],dtype=np.int16)
sz=X.sum(1)
frac=(X@HL)/sz[:,None];rat=frac[:,0]/frac[:,1]
for i,fid in enumerate(F):
 r=original.set_index('formula_id').loc[fid]
 assert int(sz[i])==int(r.overlap_positive_herbs)
 assert np.allclose(frac[i],[r[c+'_fraction'] for c in C])
 assert np.isclose(rat[i],r.PSH_BIR_ratio)
groups=[np.flatnonzero(degree==n) for n in sorted(set(degree))]
members=[np.flatnonzero(row) for row in X]
pair=list(combinations(range(6),2))
bitsets=[sum(1<<int(j) for j in np.flatnonzero(row)) for row in B]
labelbits=[sum(1<<int(j) for j in np.flatnonzero(L[:,c])) for c in range(3)]
def dist(v):return np.mean([np.abs(v[i]-v[j]).mean() for i,j in pair])
def target_profile(perm):
 values=[];counts=[]
 for ix in members:
  mask=0
  for j in ix:mask|=bitsets[perm[j]]
  n=mask.bit_count();counts.append(n)
  values.append([(mask&lb).bit_count()/n for lb in labelbits])
 return np.array(values),counts
obs_tp,obs_ng=target_profile(np.arange(36))
def stats(hp,tp):return [float(np.ptp(hp[:,0]/hp[:,1])),dist(hp[:,:2]),dist(hp),dist(tp[:,:2]),dist(tp)]
names=['herb_ratio_range','herb_PSH_BIR_L1','herb_all_labels_L1','target_PSH_BIR_L1','target_all_labels_L1']
obs=stats(frac,obs_tp)
pd.DataFrame({'formula':F,'matched_herbs':sz,'unique_targets':obs_ng,'PSH_herb_fraction':frac[:,0],'BIR_herb_fraction':frac[:,1],'IV_herb_fraction':frac[:,2],'ratio':rat,'PSH_target_fraction':obs_tp[:,0],'BIR_target_fraction':obs_tp[:,1],'IV_target_fraction':obs_tp[:,2]}).to_csv(OUT/'observed_profiles.csv',index=False,encoding='utf-8-sig')
hs=pd.DataFrame({'herb':h,'matched_targets':degree,**{c:HL[:,i] for i,c in enumerate(C)},'formula_count':X.sum(0)})
hs.to_csv(OUT/'herb_audit.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(X,index=F,columns=h).to_csv(OUT/'fixed_membership.csv',encoding='utf-8-sig')
rows=[]
for model,pool in [('exact_count_stratified',np.flatnonzero(degree==1)),('unrestricted_within_cohort',np.arange(36))]:
 assert ((HL[:,:2].sum(1)==1)==np.isin(np.arange(36),[hi['麻黄'],hi['细辛']])).all()
 vals=[]
 for psh_only,bir_only in permutations(pool,2):
  ll=np.ones((36,2),dtype=np.int16);ll[psh_only,1]=0;ll[bir_only,0]=0
  ff=(X@ll)/sz[:,None]
  rr=float(np.ptp(ff[:,0]/ff[:,1]));dd=dist(ff)
  vals.append({'PSH_only_slot':h[psh_only],'BIR_only_slot':h[bir_only],'herb_ratio_range':rr,'herb_PSH_BIR_L1':dd})
 vv=pd.DataFrame(vals);vv.to_csv(OUT/(model+'_enumerated.csv'),index=False,encoding='utf-8-sig')
 for col in names[:2]:
  v=vv[col].to_numpy();o=obs[names.index(col)]
  rows.append({'model':model,'sampling':'exact_enumeration','metric':col,'observed':o,'null_mean':v.mean(),'null_q025':np.quantile(v,.025),'null_q975':np.quantile(v,.975),'delta_observed_minus_null':o-v.mean(),'p_lower':np.mean(v<=o+1e-12),'null_draws':len(v),'distinct_stat_values':len(np.unique(np.round(v,12))),'mc_se':0})
 print(model,'exact configs',len(vv),flush=True)
for model,stratified,seed in [('exact_count_stratified',True,20261116),('unrestricted_within_cohort',False,20261117)]:
 rng=np.random.default_rng(seed);out=np.empty((N,5));tg=np.empty((N,6),dtype=np.int16)
 t=time.monotonic()
 for k in range(N):
  perm=np.arange(36)
  if stratified:
   for group in groups:
    if len(group)>1:perm[group]=rng.permutation(group)
  else:perm=rng.permutation(36)
  if k<100:
   assert len(set(perm))==36
   if stratified:assert np.array_equal(degree[perm],degree)
  hp=(X@HL[perm])/sz[:,None]
  tp,cnt=target_profile(perm);tg[k]=cnt
  out[k]=stats(hp,tp)
  if k%25000==0:print(model,k,flush=True)
 d=pd.DataFrame(out,columns=names);d.to_csv(OUT/(model+'_null_draws.csv.gz'),index=False,compression='gzip')
 target_diag=[]
 for j,fid in enumerate(F):target_diag.append({'model':model,'formula':fid,'observed_unique_targets':obs_ng[j],'null_mean':tg[:,j].mean(),'null_q025':np.quantile(tg[:,j],.025),'null_q975':np.quantile(tg[:,j],.975)})
 pd.DataFrame(target_diag).to_csv(OUT/(model+'_target_count_diagnostics.csv'),index=False)
 for i,col in enumerate(names):
  v=out[:,i];o=obs[i];tail=int((v<=o+1e-12).sum());p=(tail+1)/(N+1)
  rows.append({'model':model,'sampling':'iid_monte_carlo','metric':col,'observed':o,'null_mean':v.mean(),'null_q025':np.quantile(v,.025),'null_q975':np.quantile(v,.975),'delta_observed_minus_null':o-v.mean(),'p_lower':p,'null_draws':N,'distinct_stat_values':len(np.unique(np.round(v,12))),'mc_se':math.sqrt(p*(1-p)/N)})
 # Exact and simulated PSH/BIR distributions must agree within MC error.
 for metric in names[:2]:
  exact=next(r for r in rows if r['model']==model and r['metric']==metric and r['sampling']=='exact_enumeration')
  mc=rows[-5+names.index(metric)]
  assert abs(mc['p_lower']-exact['p_lower'])<max(.002,6*mc['mc_se'])
 print(model,'done seconds',round(time.monotonic()-t,1),flush=True)
pd.DataFrame(rows).to_csv(OUT/'null_model_summary.csv',index=False)
sens=[]
for threshold in [1,3,5]:
 keep=degree>=threshold
 for j,fid in enumerate(F):
  present=(X[j]>0)&keep;n=int(present.sum());v=HL[present].mean(0)
  sens.append({'minimum_matched_targets':threshold,'formula':fid,'eligible_herbs':n,'PSH_fraction':v[0],'BIR_fraction':v[1],'IV_fraction':v[2],'PSH_BIR_ratio':v[0]/v[1]})
pd.DataFrame(sens).to_csv(OUT/'minimum_target_coverage_sensitivity.csv',index=False)
edge_uniq=m[['herb','target_symbol','evidence_type']].drop_duplicates()
edge_uniq.groupby('evidence_type').size().rename('unique_herb_target_evidence_records').to_csv(OUT/'evidence_layer_counts.csv')
ref=m[m.evidence_type=='reference_mined_target_association']
ref.groupby('formula_id').agg(herbs=('herb','nunique'),genes=('target_symbol','nunique'),raw_rows=('target_symbol','size')).to_csv(OUT/'reference_mined_coverage_not_validated.csv')
manifest={'date':'2026-11-16','python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'seed_stratified':20261116,'seed_unrestricted':20261117,'monte_carlo_per_model':N,'exact_stratified_configs':30,'exact_unrestricted_configs':1260,'formulas':6,'unique_herbs_all':int(f.standardized_herb_id.nunique()),'matched_herbs':36,'unique_targets':140,'unique_herb_target_pairs':418,'formula_repeated_rows':770,'matched_formula_herb_memberships':int(X.sum()),'swappable_herbs_exact_count':sum(len(g) for g in groups if len(g)>1),'degree_group_sizes':{int(degree[g[0]]):len(g) for g in groups},'inputs':{key:{'path':value,'sha256':hashlib.sha256((ROOT/value).read_bytes()).hexdigest()} for key,value in FILES.items()},'validation':'All input/profile/invariant/enumeration-vs-simulation assertions passed.','limitations':['within_cohort_only_no_external_background','fixed_unvalidated_classification','mixed_evidence_no_pharmacological_direction','no_formula_specificity_or_HPI_validation']}
(OUT/'run_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(pd.DataFrame(rows).to_string(index=False),flush=True)
