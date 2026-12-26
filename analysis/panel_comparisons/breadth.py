from metrics import *
def robust():
 z=pd.read_csv(w/'broad_predictions.csv.gz')
 z=z[z.assay.isin(['221_693','234_707','269_747'])]
 stats=np.zeros((1000,4,6),dtype=float)
 rng=np.random.default_rng(20261217)
 for fold,d in z.groupby('fold'):
  a=d.drop_duplicates('key').sort_values('key').reset_index(drop=True)
  sc,grp=pd.factorize(a.scaffold,sort=True)
  n=len(a)
  mask=np.zeros((1000,len(grp)),bool)
  for i in range(len(mask)):mask[i,rng.choice(len(grp),int(.8*len(grp)),replace=False)]=True
  ok=mask[:,sc];k=np.ceil(ok.sum(axis=1)*.1).astype(int)
  y=d.pivot(index='key',columns='assay',values='y').loc[a.key].to_numpy(int)
  for j,arm in enumerate(arms):
   pr=d.pivot(index='key',columns='assay',values=arm).loc[a.key].to_numpy()
   order=np.argsort(-pr,axis=0,kind='stable')
   nhit=np.zeros(ok.shape,np.int8);nsel=np.zeros_like(nhit)
   for m,idx in enumerate(order.T):
    active=ok[:,idx];pick=(np.cumsum(active,axis=1,dtype=np.int32)<=k[:,None])&active
    nhit[:,idx]+=pick*y[idx,m].astype(np.int8)
    nsel[:,idx]+=pick
   scindex=np.argsort(sc);at=np.r_[0,1+np.flatnonzero(np.diff(sc[scindex]))]
   stats[:,j,0]+=nhit.sum(1)
   stats[:,j,1]+=(nhit>0).sum(1)
   stats[:,j,2]+=np.maximum.reduceat(nhit[:,scindex],at,axis=1).astype(bool).sum(1)
   stats[:,j,3]+=(nsel*y.sum(1)[None,:]).sum(1)/3
   stats[:,j,4]+=nhit.sum(1)-(nsel*y.sum(1)[None,:]).sum(1)/3
   stats[:,j,5]+=k*3
 out=[]
 for before,after in [('B','BM'),('BA','BAM')]:
  diff=stats[:,arms.index(after)]-stats[:,arms.index(before)]
  for j,unit in enumerate(['hit','parent','scaffold','allocation','matching']):
   val=diff[:,j]
   out.append(dict(contrast=after+' vs '+before,unit=unit,low=np.quantile(val,.025),median=np.median(val),high=np.quantile(val,.975),pos=(val>1e-7).mean(),zero=(abs(val)<=1e-7).mean(),neg=(val< -1e-7).mean(),mean_slots=stats[:,0,5].mean()))
 q=pd.DataFrame(out);q.to_csv(w/'broad_stability.csv',index=False)
 print(q.to_string(index=False))
if __name__=='__main__':robust()
