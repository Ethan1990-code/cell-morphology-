from setup import *
from scipy.stats import rankdata
df=pd.read_csv(w/'r14_compound_rank.csv')
assess=[];detail=[];stability=[];controls=[];over=[]
methods=arms+['other_BM','other_BAM']
pairs=[('B','BM'),('BA','BAM'),('other_BM','BM'),('other_BAM','BAM')]
for (site,pool),d in df.groupby(['site','pool']):
 if pool=='profiled_clean':continue
 d=d.sort_values('parent_key').reset_index(drop=True);k=int(np.ceil(len(d)/10))
 sl={m:d[m].rank(method='first',ascending=False).le(k) for m in methods}
 for a,m in pairs:
  plus=sl[m]&~sl[a];minus=sl[a]&~sl[m];common=sl[m]&sl[a]
  net=int(d.loc[plus,'documented'].sum()-d.loc[minus,'documented'].sum())
  untested=~d.follow_clean
  m0=int((minus&untested).sum());m1=int((plus&untested).sum())
  assess.append(dict(site=site,pool=pool,base=a,arm=m,k=k,same=int(common.sum()),new=int(plus.sum()),q_plus=int((plus&d.documented).sum()),q_minus=int((minus&d.documented).sum()),q_common=int((common&d.documented).sum()),q_change=net,additional_unknown=m1,dropped_unknown=m0,lower=net-m0,upper=net+m1,screen_change=d.loc[sl[m],'screen'].mean()-d.loc[sl[a],'screen'].mean(),high_change=d.loc[sl[m],'high'].mean()-d.loc[sl[a],'high'].mean()))
 if pool=='complete':
  t=d[['parent_key','drug','scaffold','q','any_active','follow','screen']].copy()
  for m in methods:t[m]=sl[m].astype(int)
  detail.append(t.assign(site=site))
 # Delete one scaffold at a time, retaining exactly k slots, then 80% subsamples without replacement with original fixed rankings.
 ids,unique=pd.factorize(d.scaffold,sort=True);n=len(unique)
 rng=np.random.default_rng(20261222)
 for mode in ['leave_one_out','80pct']:
  if mode=='leave_one_out':available=np.arange(n)[:,None]!=ids[None,:]
  else:
   ns=int(np.floor(.8*n))
   included=np.zeros((2000,n),dtype=bool)
   included[np.arange(2000)[:,None],np.argsort(rng.random((2000,n)),axis=1)[:,:ns]]=True
   available=included[:,ids]
  num=np.full(len(available),k,dtype=int) if mode=='leave_one_out' else (available.sum(1)+9)//10
  y=d.documented.to_numpy();r={}
  for m in methods:
   jj=np.argsort(-d[m].to_numpy(),kind='stable'); ok=available[:,jj];take=ok&(ok.cumsum(1)<=num[:,None])
   assert (take.sum(1)==num).all()
   r[m]=(take&y[jj]).sum(1)
  for a,m in pairs:
   dd=r[m]-r[a]
   stability.append(dict(site=site,pool=pool,base=a,arm=m,scheme=mode,draws=len(dd),min_slots=int(num.min()),max_slots=int(num.max()),min_net=int(dd.min()),max_net=int(dd.max()),median=float(np.median(dd)),pos=float((dd>0).mean()),eq=float((dd==0).mean()),negative=float((dd<0).mean())))
 # Use raw 3-point measurements (two wells at each of three doses). No official category inferred.
 if pool in ['all','no_flag']:
  sub=pd.read_csv(w/'linked.csv.gz')
  sub=sub[(sub.site==site)&sub.rxr&sub.parent_key.isin(d.parent_key)]
  rng=np.random.default_rng(20261222)
  draw=rng.integers(0,n,size=(2000,n))
  # rank correlation difference, paired resampling of scaffold groups across all three modes with recalculated ranks
  lens=np.bincount(ids);key=np.argsort(ids);loc=np.r_[0,np.cumsum(lens)[:-1]]
  sample=np.full((2000,int(lens[draw].sum(1).max())),-1,dtype=int)
  row=np.arange(2000)[:,None]
  starts=lens[draw].cumsum(1)-lens[draw]
  for m in range(lens.max()):
   mask=lens[draw]>m
   sample[np.broadcast_to(row,mask.shape)[mask],starts[mask]+m]=key[loc[draw][mask]+m]
  def corrmat(arr):
   pos=arr[sample];pos[sample<0]=np.nan
   mat=rankdata(pos,axis=1,nan_policy='omit')
   mat-=np.nanmean(mat,axis=1,keepdims=True)
   return np.nan_to_num(mat/np.sqrt(np.nansum(mat**2,axis=1,keepdims=True)))
  rhos=[]
  for aa,y in sub.groupby('assay'):
   s=y.set_index('parent_key').loc[d.parent_key]
   cc={m:corrmat(s[m].values) for m in arms+['screen_max','screen_high']}
   for b,a in pairs[:2]:
    for target in ['screen_max','screen_high']:
     dx=((cc[a]-cc[b])*cc[target]).sum(1)
     rhos.append((a,target,dx))
  for b,a in pairs[:2]:
   for target in ['screen_max','screen_high']:
    dif=np.mean([dd for m,y,dd in rhos if m==a and y==target],axis=0)
    lo,med,hi=np.quantile(dif,[.025,.5,.975])
    summary=pd.read_csv(w/'screen_rank.csv')
    col='rho' if target=='screen_max' else 'rho_high'
    vals=summary[(summary.site==site)&(summary['pop']==('all182' if pool=='all' else 'no_flag'))].groupby('arm')[col].mean()
    controls.append(dict(site=site,pool=pool,n=len(d),base=b,arm=a,measure=target,before=vals[b],after=vals[a],change=vals[a]-vals[b],low=lo,high=hi))
a=pd.DataFrame(assess);b=pd.DataFrame(stability);c=pd.DataFrame(controls);dd=pd.concat(detail)
save(a,'bounds.csv');save(b,'stability.csv');save(c,'raw_screen_uncertainty.csv');save(dd,'drug_membership.csv')
for arm in methods:
 xx=dd[dd[arm].eq(1)&dd.q.gt(0)]
 over.append(dict(arm=arm,all_three=sum(xx.parent_key.value_counts()==3),any_site=xx.parent_key.nunique(),sum_hits=len(xx)))
save(pd.DataFrame(over),'three_site_overlap.csv')
print(a[(a.pool=='complete')&(a.arm=='BM')].drop(columns=['screen_change','high_change']).to_string(index=0))
print(b[(b.pool=='complete')&(b.arm=='BM')].round(4).to_string(index=0))
print(c[(c.pool=='all')&(c.arm=='BM')].round(4).to_string(index=0))
print(pd.DataFrame(over).to_string(index=0))
