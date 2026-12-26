from pathlib import Path
import pandas as pd
import numpy as np
from sklearn.metrics import average_precision_score as ap
out=Path(__file__).resolve().parent
d=out.parent/'EUOS_locked_fusion_evaluation_2026-09-21_v2'
def load(v):
 return pd.read_csv(out.parent/f'EUOS_locked_fusion_evaluation_2026-09-21_v{v}'/'scored_predictions.csv')
def hits(y,p,keys,f):
 k=int(np.ceil(f*len(y)));return sum(y[np.lexsort((keys,-p))[:k]])
def summary(frame,arms):
 rows=[]
 for groups,g in frame.groupby(['panel','assay','source','seed']):
  assert g.key.is_unique
  assert np.isfinite(g[arms]).all().all()
  y=g.y.to_numpy();keys=g.key.to_numpy()
  for arm in arms:
   p=g[arm].to_numpy();r=dict(zip(['panel','assay','source','seed'],groups))
   rows.append(dict(**r,model=arm,n=len(y),active=int(y.sum()),scaffolds=g.scaffold.nunique(),brier=np.mean((p-y)**2),ap=ap(y,p),**{f'hits{int(f*100)}':hits(y,p,keys,f) for f in [.05,.1,.2]}))
 return rows
def bootstrap(g,left,right):
 # Paired scaffold resampling of fixed predictions including a fresh ranking per replicate.
 rng=np.random.default_rng(12011);y=g.y.to_numpy();k=g.key.to_numpy();l=g[left].to_numpy();r=g[right].to_numpy()
 groups=list(g.reset_index(drop=True).groupby('scaffold').indices.values())
 def one(ix):
  yy=y[ix];ll=l[ix];rr=r[ix];kk=k[ix]
  return [np.mean((rr-yy)**2-(ll-yy)**2),ap(yy,ll)-ap(yy,rr),*[hits(yy,ll,kk,f)-hits(yy,rr,kk,f) for f in [.05,.10,.20]]]
 values=[one(np.arange(len(y)))]
 for _ in range(1000):
  ix=np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))])
  if np.unique(y[ix]).size==2:values.append(one(ix))
 arr=np.asarray(values);result={'valid':len(arr)-1}
 for i,m in enumerate(['brier_gain','ap_gain','delta_hits5','delta_hits10','delta_hits20']):
  result[m],result[m+'_low'],result[m+'_high']=arr[0,i],*np.quantile(arr[1:,i],[.025,.975])
 return result
if __name__=='__main__':
 h=pd.read_csv(out/'harmonized_predictions.csv.gz')
 assert set(h.assay)=={'SR-MMP','SR-ARE'} and len(h.groupby(['panel','assay','source','seed']))==30
 original=load(2).query("partition=='strict_holdout' and family=='lr' and site=='USC_HepG2'").rename(columns={'parent_key':'key','site':'source'}).assign(seed=0,panel='locked_lr')
 pd.DataFrame(summary(h,['B','BA','BM','BAM'])+summary(original,['B','M','F','similarity_natural'])).to_csv(out/'metrics_and_hits.csv',index=False)
 boot=[]
 for (assay,site),g in h[h.panel=='strict_external'].groupby(['assay','source']):
  for left,right in [('BM','B'),('BAM','BA')]:
   boot.append(dict(panel='strict_external',assay=assay,site=site,comparison=left+' vs '+right,**bootstrap(g,left,right)))
 for assay,g in original.groupby('assay'):
  for left in ['F','M','similarity_natural']:
   boot.append(dict(panel='locked_lr',assay=assay,site='USC_HepG2',comparison=left+' vs B',**bootstrap(g,left,'B')))
 pd.DataFrame(boot).to_csv(out/'paired_uncertainty.csv',index=False)
 versions=[];changes=[]
 for v in [1,2]:
  g=load(v).query("partition=='strict_holdout' and site=='USC_HepG2'")
  for (assay,family),part in g.groupby(['assay','family']):
   versions.append(dict(version=v,assay=assay,family=family,n=len(part),pos=int(part.y.sum()),gain=np.mean((part.B-part.y)**2-(part.F-part.y)**2),ap_gain=ap(part.y,part.F)-ap(part.y,part.B)))
  if v==1: v1=g
  else:
   idx=['parent_key','assay','family']
   both=v1.merge(g,on=idx,suffixes=('_old','_new'),validate='one_to_one')
   assert (both.y_new==both.y_old).all()
   for (assay,family),t in both.groupby(['assay','family']):
    changes.append(dict(assay=assay,family=family,max_common_change_B=abs(t.B_new-t.B_old).max(),max_common_change_F=abs(t.F_new-t.F_old).max(),removed='|'.join(sorted(set(v1.parent_key)-set(g.parent_key)))))
 pd.DataFrame(versions).to_csv(out/'version_replay.csv',index=False)
 pd.DataFrame(changes).to_csv(out/'version_common_predictions.csv',index=False)

