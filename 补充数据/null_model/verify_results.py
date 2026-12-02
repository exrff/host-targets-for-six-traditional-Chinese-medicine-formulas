"""Independent brute-force check of the 30-state reduced enumeration."""
from pathlib import Path
from itertools import permutations
import json,hashlib
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent
herbs=pd.read_csv(R/'herb_audit.csv')
X=pd.read_csv(R/'fixed_membership.csv',index_col=0).loc[:,herbs.herb].to_numpy()
single=np.flatnonzero(herbs.matched_targets.to_numpy()==1)
labels=herbs[['PSH','BIR']].to_numpy()
obs=np.ptp((X@labels)[:,0]/(X@labels)[:,1])
values=[]
for order in permutations(single):
    shuffled=labels.copy();shuffled[single]=labels[list(order)]
    counts=X@shuffled
    values.append(np.ptp(counts[:,0]/counts[:,1]))
p=np.mean(np.array(values)<=obs+1e-12)
exact=pd.read_csv(R/'exact_count_stratified_enumerated.csv')
assert len(values)==720 and len(exact)==30
assert np.isclose(p,.8)
assert np.isclose(np.mean(values),exact.herb_ratio_range.mean())
manifest=json.loads((R/'run_manifest.json').read_text(encoding='utf-8'))
for record in manifest['inputs'].values():
    assert hashlib.sha256((R.parent/record['path']).read_bytes()).hexdigest()==record['sha256']
summary=pd.read_csv(R/'null_model_summary.csv')
assert (summary.p_lower.between(0,1)).all()
assert (summary.loc[summary.sampling=='iid_monte_carlo','p_lower']>0).all()
report={'independent_full_single_target_permutations':len(values),'reduced_configurations':len(exact),'exact_p_verified':p,'original_input_hashes_unchanged':True,'status':'passed'}
(R/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report))
