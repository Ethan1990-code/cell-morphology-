from setup import *
from scipy.stats import spearmanr
def data(x):
 basket=[];detail=[];single=[];raw=[]
 for site,d in x.groupby('site'):
  d=d.copy()
  # Orientation 1=best within mode; equal weights first over targets within the same bundle, then bundles.
  d[arms]=d.groupby('assay')[arms].rank()
  donors=d[~d.assay.str.startswith(('RXR','RAR'))]
  assert donors.assay.nunique()==5 and donors.Bundle_ID.nunique()==4
  score=donors.groupby(['parent_key','Bundle_ID'])[arms].mean().groupby('parent_key').mean().add_prefix('other_')
  rx=d[d.rxr].join(score,on='parent_key')
  methods=arms+list(score)
  for pop in ['known','all']:
   work=rx[rx.usable] if pop=='known' else rx
   for m in methods:
    ranked=work.sort_values([m,'parent_key'],ascending=[False,True])
    xq=ranked[ranked.groupby('assay').cumcount()<np.ceil(ranked.groupby('assay').usable.transform('sum')*.1)]
    pos=xq[xq.q_ok]
    raw.append(dict(site=site,arm=m,pool=pop,k=len(xq),q=len(pos),q_drugs=pos.parent_key.nunique(),follow=int((xq.followed&~xq.flag).sum()),flags=xq.flag.sum(),any_active=xq.y.sum()))
  ids=rx.groupby('parent_key').agg(drug=('Compound','first'),scaffold=('scaffold','first'),complete=('usable','all'),q=('q_ok','sum'),any_active=('y','max'),flag=('flag','any'),q_all=('Q','sum'),follow=('followed','all'),screen=('screen_pct','mean'),high=('high_pct','mean'))
  ids=ids.join(rx.groupby('parent_key')[methods].mean()).reset_index()
  ids['documented']=ids.q.gt(0);ids['multi']=ids.q.eq(3)
  ids['follow_clean']=ids.follow&~ids.flag
  for group,j in [('complete',ids[ids.complete]),('no_flag',ids[~ids.flag]),('all',ids),('profiled_clean',ids[ids.follow_clean])]:
   # Mean ranks within the same population (no selection on assay activity except in designated diagnostics)
   n=len(j);k=int(np.ceil(.1*n))
   dd=d[d.parent_key.isin(j.parent_key)].copy()
   dd[arms]=dd.groupby('assay')[arms].rank()
   sc=dd[~dd.assay.str.startswith(('RXR','RAR'))].groupby(['parent_key','Bundle_ID'])[arms].mean().groupby('parent_key').mean().add_prefix('other_')
   sc=sc.join(dd[dd.rxr].groupby('parent_key')[arms].mean())
   js=j.drop(columns=methods).join(sc,on='parent_key')
   detail.append(js.assign(site=site,pool=group))
   for m in methods:
    z=js.sort_values([m,'parent_key'],ascending=[False,True]).head(k)
    single.append(z[['parent_key','drug','scaffold','q','q_all','flag','follow','any_active','screen']].assign(site=site,arm=m,pool=group))
    basket.append(dict(site=site,arm=m,pool=group,n=n,k=k,q_available=int(js.documented.sum()),q_drugs=int(z.documented.sum()),q_scaffolds=z[z.documented].scaffold.nunique(),q_all_drugs=int(z.q_all.gt(0).sum()),flags=int(z.flag.sum()),multi=int(z.multi.sum()),follow_clean=int(z.follow_clean.sum()),y_active=int(z.any_active.eq(1).sum()),rho=spearmanr(js[m],js.screen).statistic,high_rho=spearmanr(js[m],js.high).statistic,screen_mean=z.screen.mean(),ties=int((js[m]==z[m].iloc[-1]).sum())))
 return pd.DataFrame(raw),pd.DataFrame(basket),pd.concat(single),pd.concat(detail)
if __name__=='__main__':
 x=pd.read_csv(w/'linked.csv.gz')
 for k in ['r14','no_conflict']:
  if k=='no_conflict':
   xx=pd.read_csv(v/'no_conflict_predictions.csv.gz')
   dx=xx.merge(x[['site']+ids+['screen_pct','high_pct','followed','rxr','Bundle_ID','usable']],on=['site']+ids,validate='1:1')
   assert len(dx)==len(xx)==181*3*9
  else:dx=x
  r,b,s,j=data(dx)
  for d,n in [(r,'other_order'),(b,'same_budget'),(s,'same_budget_drugs'),(j,'compound_rank')]:save(d,k+'_'+n+'.csv')
  print(k,b.pivot(index=['site','pool','k'],columns='arm',values='q_drugs').to_string())
  if k=='r14':print('original 47',r[r.pool=='known'].pivot(index='site',columns='arm',values='q').to_string())
