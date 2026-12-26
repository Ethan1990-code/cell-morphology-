from pathlib import Path
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
out=Path(__file__).resolve().parent
project=out.parents[1]
d=out.parent/'EUOS_locked_fusion_evaluation_2026-09-21_v2'
raw=pd.read_csv(project/'data/positive_controls_2026-09-08/EveBio/evebio_assay_data_smiles.csv')
assays=list(raw.columns[3:]);rdBase.DisableLog('rdApp.*')
def key(smiles):
 if pd.isna(smiles): return None
 m=Chem.MolFromSmiles(smiles)
 return Chem.MolToInchiKey(rdMolStandardize.FragmentParent(m)) if m else None
raw['parent_key']=raw.SMILES.map(key)
raw=raw.dropna(subset=['parent_key'])
by=raw.groupby('parent_key')[assays]
labels=by.first().mask(by.nunique()>1)
u=pd.read_csv(d/'unit_partition_labels.csv').query('all_hepg2_observed').set_index('parent_key')
joined=u[['partition','scaffold']].join(labels,how='inner')
rows=[]
for assay in assays:
 row={'assay':assay}
 for pop in ['development','strict_holdout']:
  g=joined.query('partition==@pop').dropna(subset=[assay]);assert set(g[assay])<={0,1}
  row.update({pop+'_n':len(g),pop+'_pos':int(g[assay].sum()),pop+'_scaffolds':g.scaffold.nunique()})
 row['eligible']=all(row[k+'_pos']>=20 and row[k+'_n']-row[k+'_pos']>=20 and row[k+'_scaffolds']>=10 for k in ['development','strict_holdout'])
 rows.append(row)
pd.DataFrame(rows).to_csv(out/'evebio_cross_assay_eligibility.csv',index=False)
print(len(labels),joined.partition.value_counts().to_dict(),len(rows),sum(x['eligible'] for x in rows),max(x['strict_holdout_pos'] for x in rows))

