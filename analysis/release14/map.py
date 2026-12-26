from inputs import *
from rdkit import Chem,rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
rdBase.DisableLog('rdApp.*')
def parent(s):
 if pd.isna(s):return None
 m=Chem.MolFromSmiles(s)
 if m is None:return None
 return Chem.MolToInchiKey(rdMolStandardize.FragmentParent(m))
if __name__=='__main__':
 old,allc=olddata()
 keys=sorted(old.key.unique())
 uu=pd.read_csv(t/'evebio_profiles/unit_partition_labels.csv')
 a=pd.read_csv(e/'evebio_assay_data_smiles.csv')
 a['key']=a.SMILES.map(parent)
 b=zcsv('compound_table')
 b['key14']=b.SMILES.map(parent)
 b['official']=b.Inchikey
 print('old, new',a.shape,b.shape,'missing',a.key.isna().sum(),b.key14.isna().sum(),b.Inchikey.isna().sum())
 print('old vs new names',len(set(a.Compound)&set(b.Compound)),a.Compound.nunique(),b.Compound.nunique())
 m=a[a.key.isin(keys)].copy()
 b=b.rename(columns={'SMILES':'smiles14'})
 print('old parents',len(m),m.key.nunique(),'of',len(keys),'new direct',len(set(keys)&set(b.key14)))
 print('duplicates old',m[m.key.duplicated(False)][['Compound','key']].to_string(index=False))
 j=m[['Compound','SMILES','key']].merge(b[['Compound_ID','Compound','key14','official','smiles14']],on='Compound',how='left',validate='m:1')
 print('on name',j.Compound_ID.notna().sum(),'same parent',j.key.eq(j.key14).sum(),'same official',j.key.eq(j.official).sum())
 print(j[j.key!=j.key14][['Compound','key','key14','official']].head(14).to_string(index=False))
 save(j,'name_check.csv')
 f=pd.read_csv(w/'frozen_assays.csv')
 assays=f.Assay_ID.unique()
 d=zcsv('detailed_result_table',low_memory=False)
 d=d[d.Assay_ID.isin(assays)].copy()
 print('all original assays in detail',len(d),d.duplicated(['Assay_ID','Compound_ID']).sum(),d.Final_Category.value_counts(dropna=False).to_dict())
 print('flags',d[['Frequency_Flag','Viability_Flag','Progressed']].value_counts(dropna=False).to_dict())
 print(d.columns.tolist())
 s=zcsv('summary_result_table',low_memory=False)
 s=s[s.Assay_ID.isin(assays)].copy()
 print('summary',s.Result.value_counts(dropna=False).to_dict(),s.duplicated(['Assay_ID','Compound_ID']).sum())
 save(d,'detail13.csv.gz');save(s,'summary13.csv.gz')
 k=uu[(uu.parent_key.isin(keys))|(uu.partition.eq('development')&uu.all_hepg2_observed&uu[f.assay].notna().any(axis=1))]
 print('train+test',len(k))
 dev=a[a.key.isin(k.parent_key)].merge(b[['Compound_ID','Compound','key14','official','smiles14']],on='Compound',how='left',validate='m:1')
 print('dev test overlap',len(dev),dev.key.nunique(),dev.key.eq(dev.key14).sum(),dev.Compound_ID.isna().sum())
 save(dev[['key','Compound','SMILES','Compound_ID','key14','smiles14','official']],'dev_name_check.csv')

