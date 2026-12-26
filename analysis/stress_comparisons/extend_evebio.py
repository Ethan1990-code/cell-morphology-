"""Secondary, post-review 170-assay eligibility screen. Score all qualifying assays."""
from pathlib import Path
import sys,shutil,json
import pandas as pd
import numpy as np
from threadpoolctl import threadpool_limits
from matched_and_external import predict,eu
import assay_coverage as ac
out=Path(__file__).resolve().parent
ext=out/'evebio_profiles'; ext.mkdir(exist_ok=True)
sys.path.insert(0,str(eu.INTAKE))
import prepare_profiles as prep
import intake
u=pd.read_csv(eu.HERE/'unit_partition_labels.csv')
u=u.merge(ac.labels,on='parent_key',how='left',validate='one_to_one')
eligible=pd.read_csv(out/'evebio_cross_assay_eligibility.csv').query('eligible').assay.tolist()
assert eligible
u.to_csv(ext/'unit_partition_labels.csv',index=False)
for f in ['feature_schemas.json','compound_identity.csv','well_coverage.csv.gz','profile_file_manifest.csv']:
 shutil.copyfile(eu.INTAKE/f,ext/f)
prep.ASSAYS=eligible;prep.OUT=ext
# Override the original reporting destination; never modify archived inputs.
def save(name,data):
 if name=='preprocessing_decisions.json': data['sample_rule']='Exact-parent matches with a nonmissing eligible EveBio label, no response-based filtering'
 (ext/name).write_text(json.dumps(data,indent=2,default=str),encoding='utf8')
prep.save_json=save
if not (ext/'profiles_preparation_summary.json').exists(): prep.main()
eu.HERE=ext;eu.INTAKE=ext
rows=[]
with threadpool_limits(1):
 for assay in eligible:
  frame,X=eu.load_data(assay)
  tr=np.flatnonzero(frame.partition.eq('development')&frame.site.isin(eu.DEVS))
  te=np.flatnonzero(frame.partition.eq('strict_holdout')&frame.site.isin(['USC_HepG2','FMP_HepG2','FMP_U2OS']))
  real=frame.iloc[te].query("site=='USC_HepG2'"); expected=ac.joined.query("partition=='strict_holdout'")[assay].dropna()
  assert len(real)==len(expected) and int(real.y.sum())==expected.sum()
  pred=predict(X['S'],X['C'],X['M'],np.zeros(X['M'].shape[1]),tr,te,frame.y.to_numpy(),eu.weights(frame.iloc[tr]))
  rows.append(pred.assign(assay=assay,site=frame.site.to_numpy()[te],key=frame.parent_key.to_numpy()[te],scaffold=frame.scaffold.to_numpy()[te],y=frame.y.to_numpy()[te]))
pd.concat(rows).to_csv(out/'evebio_extension_predictions.csv.gz',index=False)
print('scored',len(rows))

