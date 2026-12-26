from summarize import *
def main():
 sl,z=frames()
 old=sl[sl.plan=='r14_full'].copy()
 old['group']=np.where(old.assay.str.startswith('RXR'),'RXR',old.assay)
 rows=[];gains=[]
 for (site,pool,arm),g in old.groupby(['site','pool','arm']):
  for name,s in [('all',g),('RXR',g[g.group=='RXR']),('other6',g[g.group!='RXR'])]:
   q=s[s.q_ok.eq(True)]
   a=s[s.y.eq(1)]
   rows.append(dict(site=site,pool=pool,arm=arm,family=name,slots=len(s),active=len(a),active_drugs=a.parent_key.nunique(),quantified=len(q),q_11_levels=int(q.levels.eq(11).sum()),q_drugs=q.parent_key.nunique(),q_drug_group=q.drop_duplicates(['parent_key','group']).shape[0],q_scaffolds=q.scaffold.nunique(),q_median=q.pXC50.median(),q_without_top_drug=len(q)-int(q.parent_key.value_counts().max()),q_multihit_drugs=int(q.parent_key.value_counts().gt(1).sum()),q_in_RXR_all3=int(q[q.group=='RXR'].parent_key.value_counts().eq(3).sum())))
 save(pd.DataFrame(rows),'r14_rxr.csv')
 for (plan,site),g in z.dropna(subset=['y']).groupby(['plan','site']):
  for b,a in [('B','BM'),('BA','BAM')]:
   g=g.copy()
   g['brier_base']=(g[b]-g.y)**2;g['brier_new']=(g[a]-g.y)**2
   score=g.groupby('assay')[['brier_base','brier_new']].mean()
   gains.append(dict(plan=plan,site=site,contrast=a+' vs '+b,n=len(g),base=score.brier_base.mean(),new=score.brier_new.mean(),gain=(score.brier_base-score.brier_new).mean(),positive=int((score.brier_base>score.brier_new).sum())))
 save(pd.DataFrame(gains),'brier_recheck.csv')
 boot=[]
 for site,g in z[(z.plan=='r14_full')&z.y.notna()].groupby('site'):
  g=g.copy().reset_index(drop=True)
  sc,groups=pd.factorize(g.scaffold,sort=True);N=len(groups)
  rng=np.random.default_rng(20261217);r=2000
  mult=rng.multinomial(N,np.ones(N)/N,r).astype(np.int32)
  g['rxr']=g.assay.str.startswith('RXR')
  for lab,dat in [('all',g),('RXR',g[g.rxr]),('other6',g[~g.rxr])]:
   counts=np.zeros((4,r,3));k=np.zeros(r);nass=dat.assay.nunique()
   for ass,a in dat.groupby('assay'):
    wt=mult[:,sc[a.index]];n=wt.sum(axis=1);kk=(n+9)//10;k+=kk
    for i,arm in enumerate(arms):
     o=np.argsort(-a[arm].values,kind='stable')
     u=wt[:,o];num=np.minimum(u,np.maximum(0,kk[:,None]-u.cumsum(axis=1)+u))
     assert np.all(num.sum(axis=1)==kk)
     counts[i,:,0]+=(num*a.y.values[o]).sum(1)
     counts[i,:,1]+=(num*a.q_ok.to_numpy(dtype=float)[o]).sum(1)
     counts[i,:,2]+=(wt*(a.y.values-a[arm].values)**2).sum(1)/n/nass
   for b,a in [('B','BM'),('BA','BAM')]:
    d=counts[arms.index(a)]-counts[arms.index(b)]
    for stat,values in [('hit_diff',d[:,0]/k),('q_diff',d[:,1]/k),('brier_gain',-d[:,2])]:
     ci=np.quantile(values,[.025,.5,.975])
     boot.append(dict(site=site,family=lab,contrast=a+' vs '+b,measure=stat,scaffolds=N,low=ci[0],median=ci[1],high=ci[2],replicates=r))
 df=pd.DataFrame(boot);save(df,'r14_uncertainty.csv')
 print(df[(df.family=='all')&(df.contrast=='BM vs B')].round(4).to_string(index=0))
if __name__=='__main__':main()
