from setup import *
# Verify top-list values against the initial 3-point readout available for every parent. The means of percentile ranks are kept fixed at the full-panel reference.
x=pd.read_csv(w/'r14_compound_rank.csv')
d=pd.read_csv(w/'linked.csv.gz')
r=d[(d.site=='FMP_U2OS')&d.rxr]
assert len(r)==546 and r.screen_max.notna().all()
rows=[]
for (site,pool),g in x[x.pool.isin(['all','complete'])].groupby(['site','pool']):
 g=g.sort_values('parent_key').reset_index(drop=True)
 sc,ids=pd.factorize(g.scaffold,sort=True);n=len(ids);k=int(np.ceil(len(g)/10))
 rng=np.random.default_rng(20261222)
 ww=rng.multinomial(n,np.ones(n)/n,2000)[:,sc]
 cut=(ww.sum(1)+9)//10
 for base,arm in [('B','BM'),('BA','BAM'),('other_BM','BM')]:
  for metric in ['screen','high']:
   s=[]
   for m in [base,arm]:
    order=np.argsort(-g[m].values,kind='stable')
    wt=ww[:,order];y=g[metric].to_numpy()[order]
    sel=np.minimum(wt,np.maximum(0,cut[:,None]-wt.cumsum(1)+wt))
    assert (sel.sum(1)==cut).all()
    s.append((y[:k].mean(),(sel*y).sum(1)/cut))
   lo,hi=np.quantile(s[1][1]-s[0][1],[.025,.975])
   rows.append(dict(site=site,pool=pool,k=k,base=base,arm=arm,metric=metric,before=s[0][0],after=s[1][0],diff=s[1][0]-s[0][0],lo=lo,hi=hi))
r=pd.DataFrame(rows)
b=pd.read_csv(w/'bounds.csv')
u=r[r.metric.eq('screen')].merge(b,on=['site','pool','arm','base'])
assert len(u)==18 and np.allclose(u['diff'],u.screen_change)
save(r,'screen_top.csv');print(r[(r.pool=='all')&r.metric.eq('screen')].round(4).to_string(index=False))

