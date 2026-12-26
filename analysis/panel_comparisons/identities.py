from gallery import *
from rdkit import Chem,rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
rdBase.DisableLog('rdApp.*')
v=w.parents[1]/'data/broad_inputs'
x=pd.read_csv(w/'org.csv',low_memory=False)
cross=pd.read_csv(v/'assay_matrix.csv',low_memory=False)
assert x.equals(cross.drop(columns='InChICode_standardised'))
ids=np.load(w/'idx.npy')
assert np.array_equal(pd.read_csv(w/'smiles.txt').smiles.to_numpy()[ids],x.smiles)
x['brd']=pd.read_csv(w/'bids.txt').broad_id.to_numpy()[ids]
assert x.brd.is_unique
tasks=list(json.loads((v/'coverage.json').read_text())['0.9']['n_positives'])
d=pd.read_csv(w/'cdrp.tsv',sep='\t',low_memory=False)
d['brd']=d.broad_sample.str.slice(0,13);d=d[d.brd.isin(x.brd)]
def identity(s):
 m=Chem.MolFromSmiles(str(s))
 if m is None:return ('','','')
 m=rdMolStandardize.FragmentParent(m)
 Chem.SanitizeMol(m)
 Chem.GetSymmSSSR(m)
 k=Chem.MolToInchiKey(m)
 return k,Chem.MolToSmiles(m), MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or 'ACYCLIC'
import functools
identity=functools.lru_cache(None)(identity)
core=x[['brd','smiles']+tasks].copy()
core[['key','parent','scaffold']]=[identity(sm) for sm in core.smiles]
print('identities',core.key.nunique(),core.scaffold.nunique(),flush=True)
core.to_csv(w/'broad_parent_keys.csv',index=False)
d=d[['brd','broad_sample','smiles']].copy()
d['source_key']=[identity(sm)[0] for sm in d.smiles]
d=d.merge(core.drop(columns='smiles'),on='brd',validate='m:1')
d['exact']=(d.source_key==d.key)&(d.key!='')
d['same_connectivity']=d.source_key.str[:14].eq(d.key.str[:14])&d.key.ne('')
d.to_csv(w/'broad_crosswalk.csv',index=False)
print(len(d),d.exact.sum(),d.same_connectivity.sum(),d.exact.groupby(d.brd).any().sum(),flush=True)
