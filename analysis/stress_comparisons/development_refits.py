from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score as ap
from threadpoolctl import threadpool_limits
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'EUOS_locked_fusion_evaluation_2026-09-21_v2'))
import run_models as models

def refit(assay,frame,X,rep):
 dev=frame.partition.eq('development') & frame.site.isin(models.DEVS)
 groups=sorted(frame.loc[dev,'scaffold'].unique())
 if rep:
  groups=np.random.default_rng(47100+rep).choice(groups,size=int(.8*len(groups)),replace=False)
 tr=np.flatnonzero(dev & frame.scaffold.isin(groups))
 te=np.flatnonzero(frame.partition.eq('strict_holdout') & frame.site.eq('USC_HepG2'))
 trf=frame.iloc[tr].reset_index(drop=True)
 inner=models.folds(trf)
 y=trf.y.to_numpy()
 v=frame.y.iloc[te].to_numpy()
 w=models.weights(trf)
 oof={}; predictions={}; params={}
 for arm in ['B','M','early']:
  x=X[arm][tr]; binary=0 if arm=='M' else 2048
  candidates=[]
  for C in [.01,.1,1.]:
   p=np.empty(len(y))
   for ti,vi in inner:
    fit=models.fit_model(x[ti],y[ti],trf.iloc[ti],'lr',C,binary,'dev-stability')
    p[vi]=fit.predict_proba(x[vi])[:,1]
   candidates.append((np.average((p-y)**2,weights=w),C,p))
  _,C,oof[arm]=min(candidates,key=lambda z:z[0]);params[arm]=C
  fit=models.fit_model(x,y,trf,'lr',C,binary,'dev-stability')
  predictions[arm]=fit.predict_proba(X[arm][te])[:,1]
 def options(d):
  return [(1-k)*d['B']+k*d['M'] for k in [0,.25,.5,.75,1]]+[d['early']]
 ix=np.argmin([np.average((p-y)**2,weights=w) for p in options(oof)])
 f=options(predictions)[ix]; b=predictions['B']
 return dict(assay=assay,rep=rep,train_scaffolds=len(groups),kind=['w0','w25','w50','w75','w100','early'][ix],**params,gain=np.mean((v-b)**2-(v-f)**2),ap_gain=ap(v,f)-ap(v,b))
rows=[]
with threadpool_limits(1):
 for assay in ['SR-ARE','SR-MMP']:
  frame,X=models.load_data(assay)
  for rep in range(13):
   rows.append(refit(assay,frame,X,rep))
   pd.DataFrame(rows).to_csv(out/'development_refits.csv',index=False)
   print(assay,rep,rows[-1]['gain'],flush=True)

