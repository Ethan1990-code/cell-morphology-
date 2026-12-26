from pathlib import Path
import sys,json,numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
w=Path(__file__).resolve().parent;t=w.parent/'stress_comparisons';p=w.parents[1];v=p/'data/broad_inputs'
sys.path.insert(0,str(t))
from matched_and_external import predict,eu
sites=['USC_HepG2','FMP_HepG2','FMP_U2OS']
arms=['B','BA','BM','BAM']
def add_common(raw,fam,group):
 # All models fitted only on development parents. Every model scores the full candidate pool even when that drug has no measured label for the donor task.
 rec=[]
 for site,z in raw.groupby('site'):
  assert not z.duplicated(['key','assay']).any()
  scores={a:z.pivot(index='key',columns='assay',values=a) for a in arms}
  assert all(np.isfinite(x.to_numpy()).all() for x in scores.values())
  for assay,g in z.dropna(subset=['y']).groupby('assay'):
   g=g.copy();g['family']=fam[assay];g['group']=group[assay]
   donors=[s for s in scores['B'] if fam[s]!=fam[assay]]
   if not donors: continue
   for arm,sc in scores.items():
    pc=sc.loc[g.key,donors].rank(pct=True)
    g['general_'+arm]=pc.T.groupby([group[d] for d in donors]).mean().mean().to_numpy()
   g['donor_count']=len(donors)
   rec.append(g)
 return pd.concat(rec,ignore_index=True)
def run():
 from rdkit import Chem
 from rdkit.Chem import rdFingerprintGenerator
 eu.HERE=eu.INTAKE=t/'evebio_profiles'
 u=pd.read_csv(eu.HERE/'unit_partition_labels.csv').set_index('parent_key',verify_integrity=True)
 old=pd.read_csv(t/'evebio_extension_predictions.csv.gz')
 tasks=sorted(old.assay.unique())
 bg=pd.read_csv(p/'data/positive_controls_2026-09-08/EveBio/bundle_table.csv')
 bg['assay']=bg.Target_ID+'_'+bg.Mode
 group=bg.set_index('assay').Bundle_ID.to_dict()
 fam={a:'Retinoid' if a.startswith(('RAR','RXR')) else group[a] for a in tasks}
 assert u.loc[old.key].partition.eq('strict_holdout').all()
 keys=set(old.key)
 f0=[];M=[];C=[];S=[]
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 for site in eu.SITES:
  d=np.load(eu.INTAKE/(site+'_profiles.npz'))
  g=u.loc[d['parent_key']].reset_index()
  ix=((g.partition.eq('development')&g[tasks].notna().any(axis=1)&g.site.isin(eu.DEVS)) if 'site' in g else (g.partition.eq('development')&g[tasks].notna().any(axis=1)&(site in eu.DEVS))) | (g.parent_key.isin(keys)&(site in sites))
  ix &=g.all_hepg2_observed & (d['observed_wells']>0)
  h=g[ix].copy();h['site']=site;f0.append(h)
  M.append(d['M'][ix]);C.append(d['C'][ix])
  S.append(np.asarray([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in h.parent_smiles],dtype='float32'))
 f=pd.concat(f0,ignore_index=True)
 S,C,M=[np.vstack(x) for x in (S,C,M)]
 te=np.flatnonzero(f.partition.eq('strict_holdout'));assert len(te)==len(keys)*3
 out=[];log=[]
 for a in tasks:
  tr=np.flatnonzero(f.partition.eq('development')&f[a].notna())
  assert not set(f.scaffold.iloc[tr]) & set(f.scaffold.iloc[te])
  assert not set(f.connectivity.iloc[tr])&set(f.connectivity.iloc[te])
  pred=predict(S,C,M,np.zeros(M.shape[1]),tr,te,f[a].to_numpy(),eu.weights(f.iloc[tr]))
  pred=pred.assign(assay=a,site=f.site.to_numpy()[te],key=f.parent_key.to_numpy()[te],scaffold=f.scaffold.to_numpy()[te],y=f[a].to_numpy()[te])
  out.append(pred)
  log.append(dict(assay=a,n_train=f.parent_key.iloc[tr].nunique(),n_test=pred.query("site=='FMP_U2OS'").y.count(),family=fam[a]))
 z=pd.concat(out,ignore_index=True)
 chk=old.merge(z.dropna(subset=['y']),on=['assay','site','key','y','scaffold'],validate='1:1',suffixes=('_old',''))
 err=max((chk[a]-chk[a+'_old']).abs().max() for a in arms)
 print('identity',len(chk),len(old),err,flush=True)
 assert len(chk)==len(old)==z.y.notna().sum() and err<1.e-5
 z.to_csv(w/'scores_all.csv.gz',index=False)
 ev=add_common(z,fam,group)
 ev.to_csv(w/'eve_predictions.csv.gz',index=False)
 pd.DataFrame(log).to_csv(w/'development.csv',index=False)
 (w/'replay.json').write_text(json.dumps(dict(fitted=13,number_compared=4*len(chk),max_abs=err,train_test_overlap_keys=0,train_test_overlap_scaffolds=0,donor_rule='other bundles, jointly exclude RAR and RXR'),default=float),'utf-8')
if __name__=='__main__':
 with threadpool_limits(1):run()
