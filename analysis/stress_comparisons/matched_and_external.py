from pathlib import Path
import sys,warnings
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
out=Path(__file__).resolve().parent
project=out.parents[1]
orig=out.parent/'EUOS_locked_fusion_evaluation_2026-09-21_v2'
sys.path.insert(0,str(orig))
import run_models as eu
sys.path.insert(0,str(out.parent/'A2_simple_baseline_challenge_2026-09-07_v1'))
from run_simple_baseline_challenge import vehicle_mean
def predict(S,C,M,center,tr,te,y,weights):
 # Inputs are nuisance-control normalized where provided. Impute with training medians.
 keep=(np.isfinite(M[tr]).mean(axis=0)>=.8)&(np.nanstd(M[tr],axis=0)>1.e-10)&np.isfinite(center)
 tm=M[tr][:,keep]; vm=M[te][:,keep]; med=np.nanmedian(tm,axis=0)
 tm=np.where(np.isfinite(tm),tm,med); vm=np.where(np.isfinite(vm),vm,med)
 scale=tm.std(axis=0); mean=tm.mean(axis=0)
 at=np.sqrt(np.mean(((tm-center[keep])/scale)**2,axis=1))[:,None]
 av=np.sqrt(np.mean(((vm-center[keep])/scale)**2,axis=1))[:,None]
 pca=PCA(n_components=min(64,len(tr)-1,sum(keep)),svd_solver='randomized',random_state=0)
 mt=pca.fit_transform((tm-mean)/scale); mv=pca.transform((vm-mean)/scale)
 def std(t,v):
  mean=t.mean(axis=0); sd=t.std(axis=0);sd=np.where(sd>1e-10,sd,1)
  return (t-mean)/sd,(v-mean)/sd
 ct,cv=std(C[tr],C[te]); at,av=std(at,av)
 bt,bv=np.c_[S[tr],ct],np.c_[S[te],cv]
 result={}
 for arm,(x,z) in {'B':(bt,bv),'BA':(np.c_[bt,at],np.c_[bv,av]),'BM':(np.c_[bt,mt],np.c_[bv,mv]),'BAM':(np.c_[bt,at,mt],np.c_[bv,av,mv])}.items():
  fit=LogisticRegression(C=1,solver='liblinear',max_iter=2000,random_state=0).fit(x,y[tr],sample_weight=weights)
  result[arm]=fit.predict_proba(z)[:,1]
 return pd.DataFrame(result)
def run():
 jump=project/'preprocessing/JUMP_Tox21_feasibility_2026-09-07_v1'
 j=pd.read_csv(jump/'analysis_ready_units.csv').set_index('connectivity_key')
 m=pd.read_parquet(jump/'analysis_ready_morphology.parquet').set_index('connectivity_key')
 c=pd.read_csv(project/'preprocessing/JUMP_cell_count_proxy_intake_2026-09-08_v1/cell_count_proxy_by_compound.csv').set_index('connectivity_key')
 center,nvehicle=vehicle_mean(list(m.columns))
 u=pd.read_csv(orig/'unit_partition_labels.csv').set_index('connectivity',verify_integrity=True)
 joined=u.join(j,how='inner',rsuffix='_JUMP')
 joined.to_csv(out/'chemical_overlap.csv')
 audit=[]; results=[]
 for assay in ['SR-ARE','SR-MMP']:
  f,X=eu.load_data(assay)
  f['key']=f.parent_key.str.split('-').str[0]
  sources=['USC_HepG2','FMP_HepG2','FMP_U2OS']
  common=set(joined.index[(joined.scaffold==joined.murcko_scaffold)&(joined[assay]==joined[assay+'_JUMP'])])
  for site in sources: common.intersection_update(f.loc[f.site==site,'key'])
  keys=sorted(common & set(c.index)&set(m.index))
  labels=joined.loc[keys,assay].to_numpy(int); groups=joined.loc[keys,'scaffold'].to_numpy()
  audit.append(dict(assay=assay,shared=len(joined),equal_scaffold=sum(joined.scaffold==joined.murcko_scaffold),concordant_labels=sum(joined[assay]==joined[assay+'_JUMP']),label_disagreement=int(((joined[assay]!=joined[assay+'_JUMP'])&joined[assay].notna()&joined[assay+'_JUMP'].notna()).sum()),analyzed=len(keys),positive=sum(labels),scaffolds=len(set(groups)),jump_vehicle_rows=nvehicle))
  frame=f[f.site==sources[0]].set_index('key'); ix=f[f.site==sources[0]].reset_index().set_index('key').loc[keys,'index'].to_numpy()
  S=X['S'][ix]
  data={'JUMP':(c.loc[keys,['Nuclei_Number_Object_Number']].to_numpy(),m.loc[keys].to_numpy(),center)}
  for site in sources:
   ix=f[f.site==site].reset_index().set_index('key').loc[keys,'index'].to_numpy()
   data[site]=(X['C'][ix],X['M'][ix],np.zeros(X['M'].shape[1]))
  for seed in [17,43,101]:
   for fold,(tr,te) in enumerate(StratifiedGroupKFold(5,shuffle=True,random_state=seed).split(S,labels,groups),1):
    assert not (set(groups[tr])&set(groups[te]))
    for source,(C,M,origin) in data.items():
     pred=predict(S,C,M,origin,tr,te,labels,None)
     results.append(pred.assign(panel='shared_cv',assay=assay,source=source,seed=seed,fold=fold,key=np.array(keys)[te],scaffold=groups[te],y=labels[te]))
  tr=np.flatnonzero(f.partition.eq('development')&f.site.isin(eu.DEVS))
  te=np.flatnonzero(f.partition.eq('strict_holdout')&f.site.isin(sources))
  assert not(set(f.scaffold.iloc[tr])&set(f.scaffold.iloc[te]))
  pred=predict(X['S'],X['C'],X['M'],np.zeros(X['M'].shape[1]),tr,te,f.y.to_numpy(),eu.weights(f.iloc[tr]))
  results.append(pred.assign(panel='strict_external',assay=assay,source=f.site.to_numpy()[te],seed=0,fold=0,key=f.key.to_numpy()[te],scaffold=f.scaffold.to_numpy()[te],y=f.y.to_numpy()[te]))
  pd.concat(results).to_csv(out/'harmonized_predictions.csv.gz',index=False)
  pd.DataFrame(audit).to_csv(out/'overlap_summary.csv',index=False)
  print(audit[-1],flush=True)
if __name__=='__main__':
 with threadpool_limits(1):
  run()

