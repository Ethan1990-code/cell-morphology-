from metrics import *
# Symmetric switches within observed cells, avoiding unmeasured pairs. The row and column degrees are fixed.
def draws(x,b,rng):
 a=x.pivot(index='key',columns='assay',values='y')
 Y=a.to_numpy()
 sel=b.pivot(index='key',columns='assay',values='y').reindex(index=a.index,columns=a.columns).notna().to_numpy()
 r,c=np.where(sel)
 k=np.arange(len(c))
 observed=sel.copy();ng=0;out=[]
 for n,(i,j) in enumerate(rng.integers(0,len(c),size=(150000,2))):
  if r[i]!=r[j] and c[i]!=c[j] and not sel[r[i],c[j]] and not sel[r[j],c[i]] and np.isfinite(Y[r[i],c[j]]+Y[r[j],c[i]]):
   sel[r[i],c[i]]=False;sel[r[j],c[j]]=False
   c[i],c[j]=c[j],c[i]
   sel[r[i],c[i]]=True;sel[r[j],c[j]]=True;ng+=1
  # Independent thinning clock is unrelated to acceptance.
  if n%150==0:
   active=Y[r,c]==1
   out.append([int(active.sum()),len(set(r[active]))])
 assert np.array_equal(observed.sum(1),sel.sum(1)) and np.array_equal(observed.sum(0),sel.sum(0))
 assert len(out)==1000
 if ng<1000:print('sparse switch space',ng,flush=True)
 return np.asarray(out[120:]),ng
if __name__=='__main__':
 a=pd.read_csv(w/'eve_switches.csv.gz')
 out=[]
 for site,g in a.groupby('site'):
  for arm in arms+['general_BM','general_BAM','sim']:
   x=take(g,arm); obs=metric(x)
   for seed in (20261217,20261218):
    s,n=draws(g,x,np.random.default_rng(seed))
    for i,unit in enumerate(['hits','parents']):
     out.append(dict(site=site,arm=arm,unit=unit,seed=seed,observed=obs[unit],expected=s[:,i].mean(),low=np.quantile(s[:,i],.025),high=np.quantile(s[:,i],.975),difference=obs[unit]-s[:,i].mean(),switches=n,states=len(s)))
 pd.DataFrame(out).to_csv(w/'conditional_random.csv',index=False)
