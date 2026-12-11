"""Reproduce the primary dimension readouts and constituent-process analyses from original counts and fixed GO definitions."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import sys,json,hashlib,itertools,importlib.util
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[1]
W=ROOT.parent
INPUTS=Path(os.environ.get('RESPONSE_MAP_INPUTS', str(ROOT/'inputs')))
if not INPUTS.exists(): raise FileNotFoundError('Unzip Analysis_Inputs.zip beside scripts/ or set RESPONSE_MAP_INPUTS.')
SEED=20261128
REPAIR=['TR03','TR04','TR05','TR06','TR07']
MODULES=REPAIR+['IN01','IM01']
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def csv(p):return pd.read_csv(p,keep_default_na=False)
def save(d,p):pd.DataFrame(d).to_csv(p,index=False,encoding='utf-8-sig')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def strata(lc):
 q=lambda a:np.asarray(pd.qcut(a,5,labels=False,duplicates='drop')).astype(int) if np.ptp(a)>0 else np.zeros(len(a),int)
 e=q(lc.mean(0));s=e*5
 for i in np.unique(e):s[e==i]+=q(lc[:,e==i].std(0))
 return s
def matrices(genes,sets,st):
 keys=list(sets);m=np.array([np.isin(genes,list(sets[k])) for k in keys],float).T;n=m.sum(0).astype(int)
 m/=np.maximum(n,1);b=np.zeros_like(m)
 for s in np.unique(st):b[st==s]=m[st==s].sum(0)/(st==s).sum()
 return keys,m,b,n
def measures(d,m,b,n):
 d=np.atleast_2d(d);raw=np.abs(d)@m;bg=np.abs(d)@b
 rel=np.divide(raw,bg,out=np.full_like(raw,np.nan),where=bg>1e-12);net=d@m
 for a in [raw,bg,rel,net]:a[:,n<10]=np.nan
 return {'raw':raw,'background':bg,'relative':rel,'signed':net}
def pct(a,v):
 tied=np.isclose(a,v,rtol=1e-12,atol=1e-12)
 return float((np.sum((a<v)&~tied)+.5*np.sum(tied))/len(a))
def evaluate(genes,lt,lc,sets,rng,paired=False):
 st=strata(lc);keys,m,b,n=matrices(genes,sets,st);d=lt.mean(0)-lc.mean(0);obs=measures(d,m,b,n)
 nt,nb=len(lt),len(lc);tw=rng.multinomial(nt,np.full(nt,1/nt),1000)/nt
 cw=tw if paired else rng.multinomial(nb,np.full(nb,1/nb),1000)/nb
 boot=measures(tw@lt-cw@lc,m,b,n)['relative'];lo,hi=np.quantile(boot,[.025,.975],axis=0)
 if paired:
  dd=lt-lc;h=np.array(list(itertools.product([-1,1],repeat=nt)))/nt;ld=h@dd
 else:
  choices=np.array(list(itertools.combinations(range(nt+nb),nt)));h=np.full((len(choices),nt+nb),-1/nb)
  h[np.arange(len(h))[:,None],choices]=1/nt;ld=h@np.vstack([lt,lc])
 label=measures(ld,m,b,n)['raw']
 perm=np.tile(np.arange(len(genes)),(500,1))
 for s in np.unique(st):
  ii=np.flatnonzero(st==s)
  for p in perm:p[ii]=rng.permutation(ii)
 random_raw=np.abs(d[perm])@m
 random_rel=np.divide(random_raw,obs['background'],out=np.full_like(random_raw,np.nan),where=obs['background']>1e-12)
 result=[]
 for j,k in enumerate(keys):
  r=dict(readout=k,eligible_genes=int(n[j]),full_genes=len(sets[k]),**{name:float(a[0,j]) for name,a in obs.items()},conditional_low=lo[j],conditional_high=hi[j],label_assignments=len(h))
  for name,a,v in [('label',label[:,j],r['raw']),('matched',random_rel[:,j],r['relative'])]:
   threshold = np.quantile(a, .95)
   r[name + '_percentile'] = pct(a, v)
   r[name + '_q95'] = threshold
   r[name + '_above95'] = bool(v > threshold and not np.isclose(v, threshold, rtol=1e-12, atol=1e-12))
  result.append(r)
 return result,(d,st,m,b,n)
def load_definitions(mode):
    f=csv(ROOT/'Supplementary_Tables/S2a_process_memberships.csv').rename(columns={'module':'新模块','symbol':'标准符号','HGNC_ID':'HGNC_ID','annotation_roles':'归属角色','has_experimental_evidence':'有实验类证据','IEA_only':'仅IEA'})
    full={k:set(f.loc[f['新模块']==k,'标准符号']) for k in MODULES}
    if mode=='primary':full={'repair':set.union(*(full[k] for k in REPAIR)),'inflammation':full['IN01'],'other_immune_regulation':full['IM01']}
    return f,full

def read_counts(archive_path, sample_rows):
    import csv as stdcsv, io
    from zipfile import ZipFile
    arrays = []
    with ZipFile(archive_path) as archive:
        files = {Path(name).name: name for name in archive.namelist() if name.endswith(".rc.txt")}
        for row in sample_rows:
            with archive.open(files[row["file"]]) as stream:
                reader = stdcsv.reader(io.TextIOWrapper(stream, encoding="utf-8-sig"), delimiter="\t")
                assert next(reader) == ["symbol", "read_count"]
                counts = {gene: int(value) for gene, value in reader}
                assert len(counts) == 3267
                arrays.append(counts)
    names = list(arrays[0])
    assert all(row.keys() == arrays[0].keys() for row in arrays)
    matrix = np.array([[row[gene] for row in arrays] for gene in names], dtype=np.float64)
    return names, matrix
def main(mode):
 out=ROOT/'analysis'/mode;res=out/'results';res.mkdir(parents=True,exist_ok=True);audit=out/'audit';audit.mkdir(exist_ok=True)
 f,sets=load_definitions(mode);dump(out/'frozen_readouts.json',{k:sorted(v) for k,v in sets.items()})
 # Read the original count files and supplied within-plate normalization factors, aligned by sample identity.
 import csv as stdcsv
 with (ROOT/'Supplementary_Tables/S1a_sample_manifest.csv').open(encoding='utf-8-sig') as stream:samples=list(stdcsv.DictReader(stream))
 raw_names,counts=read_counts(INPUTS/'principal/Omics_data_of_TCMs_in_THP-1_cells.zip',samples)
 panel=csv(ROOT/'Supplementary_Tables/S1d_raw_panel_identity.csv')
 mapping={r.raw_row:(r.HGNC_ID,r.approved_symbol) for r in panel.itertuples() if r.HGNC_ID}
 keep=np.array([g in mapping for g in raw_names]);genes=np.array([mapping[g][1] for g in raw_names if g in mapping]);counts=counts[keep]
 assert len(genes)==len(set(genes))==3255
 sf=csv(ROOT/'Supplementary_Tables/S1b_normalization_factors.csv').set_index('sample').factor
 factors=sf.loc[[r['sample'] for r in samples]].to_numpy(float);logs=np.log2(counts/factors+.5)
 save(samples,out/'samples.csv');save([dict(sample=r['sample'],factor=v) for r,v in zip(samples,factors)],out/'normalization_factors.csv')
 groups={};controls={}
 for i,r in enumerate(samples):
  if r['control']=='treatment':groups.setdefault((r['plate'],r['condition']),[]).append(i)
  else:controls.setdefault(r['plate'],[]).append(i)
 assert len(groups)==145 and sum(map(len,controls.values()))==83
 # The supplied manifest fixes order; selection does not use response magnitude.
 common=np.ones(len(genes),bool)
 for (plate,c),tr in groups.items():
  co=controls[plate];common&=(counts[:,tr+co]>=10).sum(1)>=min(len(tr),len(co))
 dump(out/'common_genes.json',genes[common].tolist())
 results=[];variants=[];contributions=[];evidence=[]
 for j,((plate,cond),tr) in enumerate(groups.items()):
  co=controls[plate];sel=(counts[:,tr+co]>=10).sum(1)>=min(len(tr),len(co))
  flagged=any(counts[:,i].sum()<10000 or (counts[:,i]>=10).sum()<500 for i in tr+co)
  meta=dict(order=j+1,plate=plate,condition=cond,material_cn=samples[tr[0]]['herb_cn'],QC='flagged' if flagged else 'unflagged',eligible_panel_genes=int(sel.sum()))
  rr,internal=evaluate(genes[sel],logs[sel][:,tr].T,logs[sel][:,co].T,sets,np.random.default_rng(SEED+j))
  results.extend([{**meta,**r} for r in rr]);d,st,m,b,n=internal
  # Independent scalar check of each saved point estimate.
  for k,r in zip(sets,rr):
   mm=np.isin(genes[sel],list(sets[k]));back=np.array([np.abs(d)[st==s].mean() for s in st]);ratio=np.abs(d[mm]).mean()/back[mm].mean()
   assert np.isclose(ratio,r['relative'],atol=1e-12)
  for variant in ['count5','count20','common','experimental','no_IEA_only','immune_gene_exclusion','repair_without_IN01']:
   ss=sel.copy();vsets={k:set(v) for k,v in sets.items()}
   if variant.startswith('count'):ss=(counts[:,tr+co]>=int(variant[5:])).sum(1)>=min(len(tr),len(co))
   if variant=='common':ss&=common
   if variant in ['experimental','no_IEA_only']:
    col='有实验类证据' if variant=='experimental' else '仅IEA';val='是' if variant=='experimental' else '否'
    allowed={k:set(f.loc[(f['新模块']==k)&(f[col]==val),'标准符号']) for k in MODULES}
    vsets=allowed if mode=='processes' else {'repair':set.union(*(allowed[k] for k in REPAIR)),'inflammation':allowed['IN01'],'other_immune_regulation':allowed['IM01']}
   im='IM01' if mode=='processes' else 'other_immune_regulation';ins=set(f.loc[f['新模块']=='IN01','标准符号'])
   if variant=='immune_gene_exclusion':vsets[im]-=ins
   if variant=='repair_without_IN01':
    for k in (REPAIR if mode=='processes' else ['repair']):vsets[k]-=ins
   kk,vm,vb,vn=matrices(genes[ss],vsets,strata(logs[ss][:,co].T));vv=measures(logs[ss][:,tr].mean(1)-logs[ss][:,co].mean(1),vm,vb,vn)['relative'][0]
   variants.extend([{**meta,'variant':variant,'readout':k,'relative':v,'eligible_genes':int(nn)} for k,v,nn in zip(kk,vv,vn)])
  if mode=='primary':
   for axis in ['repair','inflammation']:
    if axis=='repair':parts={k:set(f.loc[f['新模块']==k,'标准符号']) for k in REPAIR}
    else:
     parts={role:set(f.loc[(f['新模块']=='IN01')&f['归属角色'].str.split('|',regex=False).map(lambda x:role in x),'标准符号']) for role in ['process','positive_regulation','negative_regulation','regulation_unspecified']}
    pm=np.array([np.isin(genes[sel],list(v)) for v in parts.values()],float);mult=np.maximum(pm.sum(0),1);sh=pm/mult
    idx=list(sets).index(axis);bg=np.abs(d)@b[:,idx];back=np.array([np.abs(d)[st==s].mean() for s in st]);ex=sh@(np.abs(d)-back)/(n[idx]*bg)
    assert np.isclose(ex.sum(),rr[idx]['relative']-1,atol=1e-12)
    contributions.extend([{**meta,'axis':axis,'component':k,'excess_contribution':v} for k,v in zip(parts,ex)])
  if j%25==0:print(mode,'original',j+1,flush=True)
 save(results,res/'original_scores.csv');save(variants,res/'sensitivity_scores.csv')
 if contributions:save(contributions,res/'component_contributions.csv')
 original=pd.DataFrame(results);assert len(original)==145*len(sets) and original.relative.notna().all()
 # External studies use their original sample/contrast records and normalization; scores are all recomputed.
 external=[]
 for folder in ['external_wound','external_immune']:
  contrasts=json.loads((INPUTS/folder/'data/contrasts.json').read_text(encoding='utf-8'))
  cache={}
  for ci,c in enumerate(contrasts):
   acc=c['dataset'];case=c['case'];ctrl=c['control']
   if acc not in cache:cache[acc]=(pd.read_csv(INPUTS/folder/f'data/{acc}_mapped_counts.csv.gz',index_col=0),pd.read_csv(INPUTS/folder/f'data/{acc}_log2.csv.gz',index_col=0))
   C,L=cache[acc];assert C.index.equals(L.index)
   eligible=C[case+ctrl].ge(10).sum(1).ge(min(len(case),len(ctrl)));gg=L.index.to_numpy()
   for pi,(projection,universe) in enumerate([('full',set(gg)),('panel',set(genes)),('common',set(genes[common]))]):
    ss=eligible.to_numpy()&np.isin(gg,list(universe));rr,_=evaluate(gg[ss],L.loc[ss,case].T.to_numpy(),L.loc[ss,ctrl].T.to_numpy(),sets,np.random.default_rng(SEED+1000+ci+pi*100),c['pairing']=='explicit_donor')
    external.extend([{**{k:v for k,v in c.items() if k not in ['case','control','pairs']},'case_n':len(case),'control_n':len(ctrl),'projection':projection,**r} for r in rr])
   print(mode,'external',acc,c['contrast'],flush=True)
 save(external,res/'external_scores.csv')
 # Reuse independently extracted protein endpoints and identity matches only, never old transcriptional scores.
 p=csv(INPUTS/'protein/material_protein_effects.csv')
 source=csv(INPUTS/'protein/source_protein_means.csv')
 source['effect']=np.log2(source.mean_pg_ml/source.control_mean_pg_ml)
 assert np.allclose(source.effect,source.signed_log2_change,atol=1e-12)
 effects=source.pivot(index='source_code',columns='gene',values='effect').reset_index()
 p=p[['source_code','candidate_herb_cn']].drop_duplicates().merge(effects,on='source_code',validate='one_to_one')
 for name,cols in [('protein_abs4',['CCL2','CCL4','CSF2','CXCL8']),('protein_abs2',['CCL4','CXCL8'])]:p[name]=p[cols].abs().mean(axis=1)
 joined=p.merge(original,on=None,left_on='candidate_herb_cn',right_on='material_cn',validate='one_to_many')
 assert len(joined)==8*len(sets);save(joined,res/'protein_joined_new_scores.csv')
 corrs=[]
 for k,g in joined.groupby('readout',sort=False):
  for proxy in ['protein_abs4','protein_abs2']:
   for metric in ['relative','raw']:
    x=g[proxy].to_numpy(float);y=g[metric].to_numpy(float);loo=[spearmanr(np.delete(x,i),np.delete(y,i)).statistic for i in range(8)]
    corrs.append(dict(readout=k,proxy=proxy,metric=metric,n=8,rho=spearmanr(x,y).statistic,loo_min=min(loo),loo_max=max(loo),loo_all_positive=bool(min(loo)>0)))
 save(corrs,res/'protein_correlations.csv')
 summary=original.groupby('readout',sort=False).agg(n=('relative','size'),median=('relative','median'),min_eligible=('eligible_genes','min'),max_eligible=('eligible_genes','max'),label_above95=('label_above95','sum'),matched_above95=('matched_above95','sum'))
 summary.to_csv(res/'summary.csv',encoding='utf-8-sig')
 checks={'mode':mode,'seed':SEED,'original_rows':len(original),'external_rows':len(external),'protein_rows':len(joined),'QC_unflagged_conditions':original.loc[original.QC=='unflagged','condition'].nunique(),'scalar_point_checks':len(original),'bootstrap':1000,'joint_stratified_permutations':500,'normalization':'supplied within-plate positive-count median-ratio factors','definition_sha256':sha(out/'frozen_readouts.json')}
 dump(audit/'execution_checks.json',checks);print(summary.to_string(),flush=True)
if __name__=='__main__':main(sys.argv[1])
