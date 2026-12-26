from setup import *
from scipy.stats import spearmanr
x=pd.read_csv(w/'linked.csv.gz')
s=pd.read_csv(v/'r14_selected.csv.gz')
sl=s[['site','pool','arm']+ids].merge(x,on=ids+['site'],validate='m:1')
result=[]; change=[];audit=[];pairtest=[];subsets=[]
for (site,pool),h in sl.groupby(['site','pool']):
 for group,sel in [('all9',h),('RXR',h[h.rxr]),('other6',h[~h.rxr])]:
  by={}
  for arm,r in sel.groupby('arm'):
   dd=r[r.q_ok];f=r[r.followed&~r.flag];act=r[r.y.eq(1)]
   m=dict(site=site,pool=pool,group=group,arm=arm,slots=len(r),drugs=r.parent_key.nunique(),active=len(act),any_act=act.parent_key.nunique(),with_flag=int(r.flag.sum()),f_all=int(r.followed.sum()),q_all=int(r.Q.sum()),f=len(f),f_drugs=f.parent_key.nunique(),q=len(dd),q_drugs=dd.parent_key.nunique(),q_scaffolds=dd.scaffold.nunique(),other_q=len(dd)-dd.parent_key.nunique(),q_per_f=len(dd)/len(f),screen_percentile=r.screen_pct.mean(),high_percentile=r.high_pct.mean())
   result.append(m);by[arm]=m
  for base,plus in [('B','BM'),('BA','BAM')]:
   a,b=by[base],by[plus]
   df=(b['f']-a['f'])*(b['q_per_f']+a['q_per_f'])/2
   dq=(b['q_per_f']-a['q_per_f'])*(b['f']+a['f'])/2
   assert np.isclose(df+dq,b['q']-a['q'])
   q=sel[sel.q_ok&sel.arm.isin([base,plus])]
   d=q.groupby(['parent_key','Compound','scaffold','arm']).size().unstack(fill_value=0).reset_index()
   d['delta']=d[plus]-d[base];d['parent_delta']=d[plus].gt(0).astype(int)-d[base].gt(0).astype(int)
   d['before']=d[base];d['after']=d[plus]
   d=d.drop(columns=[base,plus]);audit.append(d.assign(site=site,pool=pool,group=group,contrast=plus))
   loo=d.groupby('scaffold').delta.sum(); n=d.groupby('scaffold').parent_delta.sum()
   # Actual slate comparison. No refilling of slots in this influence calculation.
   change.append(dict(site=site,pool=pool,group=group,contrast=plus,total=b['q']-a['q'],active_change=b['active']-a['active'],q_drugs=b['q_drugs']-a['q_drugs'],new_drugs=int((d.parent_delta==1).sum()),lost_drugs=int((d.parent_delta==-1).sum()),repeated=b['other_q']-a['other_q'],q_scaffolds=b['q_scaffolds']-a['q_scaffolds'],follow_term=df,within_term=dq,no_one_scaffold_min=loo.sum()-max(0,loo.max()),no_one_scaffold_max=loo.sum()-min(0,loo.min()),drug_min=n.sum()-max(0,n.max()),drug_max=n.sum()-min(0,n.min())))
for site,r in x[x.rxr].groupby('site'):
 for assay,g in r.groupby('assay'):
  for pop,rows in [('all182',g),('no_flag',g[~g.flag]),('profiled_clean',g[g.followed&~g.flag])]:
   for arm in arms:
    subsets.append(dict(site=site,assay=assay,pop=pop,n=len(rows),arm=arm,rho=spearmanr(rows[arm],rows.screen_max).statistic,rho_high=spearmanr(rows[arm],rows.screen_high).statistic))
 # At each drug with both quantified and nonquantified profiled subtypes, compare within-assay rank percentiles in 182. Each drug equal.
 r=r.copy()
 r[arms]=r.groupby('assay')[arms].rank(pct=True)
 for k,g in r[r.followed&~r.flag].groupby('parent_key'):
  if g.Q.nunique()<2:continue
  for arm in arms:
   pos=g[g.Q][arm].values;neg=g[~g.Q][arm].values;delta=pos[:,None]-neg
   pairtest.append(dict(site=site,arm=arm,key=k,drug=g.Compound.iloc[0],q=int(g.Q.sum()),pairs=delta.size,within_drug=float((np.sign(delta).mean()+1)/2),inactive=int(g.grade.eq('I11').sum())))
save(pd.DataFrame(result),'fixed_slates.csv');save(pd.DataFrame(change),'fixed_changes.csv');save(pd.concat(audit),'influence.csv');save(pd.DataFrame(subsets),'screen_rank.csv');save(pd.DataFrame(pairtest),'same_drug.csv')
print(pd.DataFrame(result).query("group=='RXR' and pool=='known_pct'")[['site','arm','drugs','active','any_act','f','f_drugs','q','q_drugs','q_scaffolds','q_per_f']].round(3).to_string(index=False))
print(pd.DataFrame(change).query("group=='RXR' and pool=='known_pct'")[['site','contrast','total','q_drugs','new_drugs','lost_drugs','repeated','follow_term','within_term','no_one_scaffold_min','drug_min']].round(2).to_string(index=False))
print(pd.DataFrame(pairtest).groupby(['site','arm']).within_drug.mean().unstack().round(3))
print(pd.DataFrame(subsets).groupby(['site','pop','arm']).rho.mean().unstack().round(3))
