"""Post-readout diagnostic. Rank every original holdout parent for every mode, without defining the candidates using label availability. Preserve the original assay quotas exactly. Unknowns can be either class independently; the shared unknowns do not change the pair contrast."""
from metrics import *
a=pd.read_csv(w/'scores_all.csv.gz')
out=[];parts=[];lost=[]
def bounds(x,left,right):
 l=x[left+'_sel'].values;r=x[right+'_sel'].values
 y=x.y.values; d=r.astype(int)-l.astype(int)
 fixed=np.sum(d*(y==1)); miss=np.isnan(y)
 delta_low=int(fixed+np.minimum(d[miss],0).sum());delta_high=int(fixed+np.maximum(d[miss],0).sum())
 # For a parent, switching a right-only unknown positive can only increase the contrast; left-only positive can only decrease it. Enumerate shared unknown as 0/1.
 pmin=pmax=0
 for key,g in x.groupby('key'):
  L=g[left+'_sel'].values;R=g[right+'_sel'].values;u=g.y.isna().to_numpy()
  p=g.y.eq(1).to_numpy()
  lv=int(any(p&L));rv=int(any(p&R))
  lo=rv-max(lv,int(any(u&L&~R)));hi=max(rv,int(any(u&R&~L)))-lv
  if any(u&L&R):lo=min(lo,0);hi=max(hi,0)
  pmin+=lo;pmax+=hi
 return dict(left=left,right=right,slots=int(l.sum()),left_missing=int((l&miss).sum()),right_missing=int((r&miss).sum()),left_observed=int((l&(y==1)).sum()),right_observed=int((r&(y==1)).sum()),lower=delta_low,upper=delta_high,parents_lower=pmin,parents_upper=pmax)
for site,g in a.groupby('site'):
 g=g.sort_values(['assay','key']).copy()
 k=np.ceil(g.groupby('assay').y.transform('count')*.1)
 assert g.groupby('assay').key.nunique().eq(162).all()
 for arm in arms:
  g[arm+'_sel']=g.groupby('assay')[arm].rank(ascending=False,method='first').le(k)
  assert g[arm+'_sel'].sum()==180
 for b,c in [('B','BM'),('BA','BAM')]:
  out.append(dict(site=site,**bounds(g,b,c)))
  for ass,h in g.groupby('assay'):parts.append(dict(site=site,assay=ass,**bounds(h,b,c)))
 lost.append(g)
pd.DataFrame(out).to_csv(w/'missing_bounds.csv',index=False);pd.DataFrame(parts).to_csv(w/'missing_by_assay.csv',index=False)
pd.concat(lost).to_csv(w/'full_candidate_slates.csv.gz',index=False)
print(pd.DataFrame(out).to_string(index=False))

