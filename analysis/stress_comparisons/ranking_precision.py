"""Joint scaffold resampling for equal-assay mean differences in AP and top-decile hits."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
out=Path(__file__).resolve().parent
d=pd.read_csv(out/'evebio_extension_predictions.csv.gz')
groups=sorted(d.scaffold.unique());ids={v:i for i,v in enumerate(groups)}
rng=np.random.default_rng(12011)
draw=np.vstack((np.ones(len(groups),int),rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=2000)))
def metrics(g,s,w):
 order=np.lexsort((g.key.to_numpy(),-s))
 s=s[order];y=g.y.to_numpy()[order];w=w[:,order];pos=w*y
 n=w.sum(axis=1);k=np.ceil(n*.10).astype(int)
 ranks=np.cumsum(w,axis=1);cum=np.cumsum(pos,axis=1)
 hits=(np.clip(k[:,None]-(ranks-w),0,w)*y).sum(axis=1)
 end=np.r_[np.where(s[:-1]!=s[1:])[0],len(s)-1]
 prec=np.divide(cum[:,end],ranks[:,end],out=np.zeros_like(cum[:,end],float),where=ranks[:,end]>0)
 ap=np.sum(prec*np.diff(cum[:,end],axis=1,prepend=0),axis=1)/cum[:,-1]
 assert abs(ap[0]-average_precision_score(y,s))<1e-10
 return np.stack([ap,hits])
rows=[]
for site,t in d.groupby('site'):
 vals={'BM':[],'BAM':[]}
 for assay,g in t.groupby('assay'):
  w=draw[:,g.scaffold.map(ids).to_numpy()]
  for a,b in [('BM','B'),('BAM','BA')]:
   vals[a].append(metrics(g,g[a].to_numpy(),w)-metrics(g,g[b].to_numpy(),w))
 for a,items in vals.items():
  m=np.mean(items,axis=0)
  for metric,v in zip(['mean_delta_AP','mean_delta_hits_top_decile'],m):
   valid=np.isfinite(v[1:]);rows.append([site,a,metric,v[0],*np.quantile(v[1:][valid],[.025,.975]),valid.sum()])
result=pd.DataFrame(rows,columns=['site','model','metric','estimate','lower','upper','valid'])
result.to_csv(out/'evebio_ranking_uncertainty.csv',index=False);print(result.round(4).to_string(index=False))

