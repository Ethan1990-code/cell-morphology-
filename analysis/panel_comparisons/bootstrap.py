"""Exploratory, fixed-model, paired scaffold bootstrap of hit rate. No bootstrap claim about distinct parents."""
from metrics import *
def run():
 z=pd.read_csv(w/'broad_predictions.csv.gz')
 z=z[z.assay.isin(['221_693','234_707','269_747'])]
 rng=np.random.default_rng(20261217)
 reps=2000
 sums=np.zeros((reps,4,4));budget=np.zeros(reps)
 for fold,d in z.groupby('fold'):
  a=d.drop_duplicates('key').sort_values('key').reset_index(drop=True)
  sc,grp=pd.factorize(a.scaffold,sort=True)
  n=len(grp)
  y=d.pivot(index='key',columns='assay',values='y').loc[a.key].to_numpy()
  pred=[d.pivot(index='key',columns='assay',values=arm).loc[a.key].to_numpy() for arm in arms]
  orders=[np.argsort(-pr,axis=0,kind='stable') for pr in pred]
  for off in range(0,reps,100):
   ss=slice(off,off+100)
   reps_w=rng.multinomial(n,np.ones(n)/n,100).astype(np.int32)[:,sc]
   k=np.ceil(reps_w.sum(axis=1)/10).astype(np.int32);budget[ss]+=k*3
   for j,order in enumerate(orders):
    for q,idx in enumerate(order.T):
     counts=reps_w[:,idx]
     used=np.maximum(0,np.minimum(k[:,None]-counts.cumsum(1,dtype=np.int32)+counts,counts))
     assert (used.sum(1)==k).all()
     sums[ss,j,0]+=(used*y[idx,q]).sum(1)
     sums[ss,j,1]+=(used*y.mean(1)[idx]).sum(1)
     sums[ss,j,2]+=(reps_w*(y[:,q]-pred[j][:,q])**2).sum(1)
    sums[ss,j,3]+=reps_w.sum(1)*3
 out=[]
 for b,c in [('B','BM'),('BA','BAM')]:
  diff=sums[:,arms.index(c)]-sums[:,arms.index(b)]
  for name,val in [('hit rate',diff[:,0]/budget),('allocation',diff[:,1]/budget),('matching',(diff[:,0]-diff[:,1])/budget),('brier',diff[:,2]/sums[:,0,3])]:
   out.append(dict(contrast=c+' vs '+b,stat=name,low=np.quantile(val,.025),median=np.median(val),high=np.quantile(val,.975)))
 df=pd.DataFrame(out);df.to_csv(w/'broad_interval.csv',index=False);print(df.to_string(index=False))
if __name__=='__main__':run()
