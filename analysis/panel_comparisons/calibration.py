from metrics import *
from scipy.special import expit,logit
from scipy.optimize import minimize
def fit(q,y,free):
 def obj(ab):
  a,b=ab; eta=a+b*q
  err=expit(eta)-y
  return np.logaddexp(0,(1-2*y)*eta).sum()+.5*(a*a+(b-1)**2),np.array([err.sum()+a,err@q+b-1])
 res=minimize(obj,[0.,1.],jac=True,method='L-BFGS-B',bounds=[(None,None),(.001,None) if free else (1,1)])
 assert res.success
 return res.x
def main():
 d=pd.read_csv(w/'eve_predictions.csv.gz')
 rng=np.random.default_rng(20261217)
 groups=[(site,x.sort_values(['assay','key']).reset_index(drop=True)) for site,x in d.groupby('site')]
 x=groups[0][1];y=x.y.to_numpy()
 sc,sn=pd.factorize(x.scaffold,sort=True)
 assays=list(x.groupby('assay').indices.values())
 data={}
 for site,g in groups:
  assert g[['key','y','assay','scaffold']].equals(x[['key','y','assay','scaffold']])
  for arm in arms:
   z=g[arm].to_numpy()
   data[(site,arm)]=(logit(np.clip(z,1e-10,1-1e-10)),[ix[np.argsort(-z[ix])] for ix in assays])
 out=[]
 for rep in range(500):
  cal=np.isin(sc,rng.choice(len(sn),int(len(sn)*.2),replace=False))
  ix=np.concatenate([rng.choice(i[cal[i]],3,replace=False) for i in assays])
  assert not set(sc[ix])&set(sc[~cal])
  for (site,arm),(q,ords) in data.items():
   chosen=[i[~cal[i]] for i in ords]
   assert all(len(j)>=math.ceil(.1*len(i)) for i,j in zip(ords,chosen))
   pay=sum(y[j[:math.ceil(.1*len(i))-3]].sum() for i,j in zip(ords,chosen))+y[ix].sum()
   nopay=sum(y[j[:math.ceil(.1*len(i))]].sum() for i,j in zip(ords,chosen))
   rec=dict(site=site,arm=arm,rep=rep,pilot_hits=y[ix].sum(),net_hits=pay,reference_hits=nopay,n_parent_cal=len(set(x.key.iloc[ix])),n_eval=sum(~cal))
   for method,(a,b) in zip(['raw','shift','slope'],[(0.,1.),fit(q[ix],y[ix],False),fit(q[ix],y[ix],True)]):
    eta=a+b*q[~cal];yy=y[~cal]
    rec[method+'_brier']=np.mean((expit(eta)-yy)**2)
    rec[method+'_logloss']=np.logaddexp(0,(1-2*yy)*eta).mean()
    rec[method+'_a']=a;rec[method+'_b']=b
   out.append(rec)
 z=pd.DataFrame(out);z.to_csv(w/'pilot_repetitions.csv.gz',index=False)
 z['change']=z.slope_brier-z.raw_brier
 z['improved']=z.change<0
 z['slots_difference']=z.net_hits-z.reference_hits
 res=z.groupby(['site','arm']).mean(numeric_only=True)
 res.to_csv(w/'pilot.csv')
 print(res[['raw_brier','shift_brier','slope_brier','slope_b','improved','net_hits','reference_hits','slots_difference']].round(4).to_string())
if __name__=='__main__':
 with threadpool_limits(1):main()
