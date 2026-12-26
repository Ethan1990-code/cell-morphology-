from metrics import *
def allocate(g,arm,rate):
 # Sort within each assay. At fixed panel sizes, ranks are equivalent to rank percentiles.
 d=g.sort_values(['assay',arm,'key'],ascending=[True,False,True]).copy()
 d['rk']=d.groupby('assay').cumcount()+1
 num=d.groupby('assay').size()
 assert num.nunique()==1
 size=math.ceil(rate*num.iloc[0]);target=size*len(num)
 basic=d[d.rk<=size].copy()
 rank=d.sort_values(['rk','assay','key'])
 used={};accepted=set();n=dict.fromkeys(num.index,0)
 for cap in range(1,len(n)+1):
  for ix,a,k in zip(rank.index,rank.assay,rank.key):
   if n[a]>=size or used.get(k,0)>=cap or ix in accepted:continue
   n[a]+=1;used[k]=used.get(k,0)+1;accepted.add(ix)
   if len(accepted)==target:break
  if len(accepted)==target:break
 capped=d.loc[sorted(accepted)]
 assert len(capped)==len(basic)==target and capped.key.nunique()==min(target,d.key.nunique())
 assert capped.groupby('assay').size().eq(size).all()
 return basic,capped
def extra(b):
 h=b[b.y==1]
 return dict(**metric(b),active_connections=h.key.str[:14].nunique(),selected_connections=b.key.str[:14].nunique())
def main():
 raw=pd.read_csv(w/'broad_predictions.csv.gz')
 qc=pd.read_csv(w/'broad_cv.csv')
 elig=qc.groupby('assay').agg({'train_pos':'min','test_pos':'min','n_scaf':'min'})
 assert (qc.test_n-qc.test_pos).min()>=20 and (qc.train_n-qc.train_pos).min()>=20
 tasks=elig.index[(elig.train_pos>=20)&(elig.test_pos>=20)&(elig.n_scaf>=10)].tolist()
 assert tasks==['221_693','234_707','269_747']
 out=[];allsets=[];random=[];loss=[]
 for panel,ass in [('core',tasks),('all',sorted(elig.index))]:
  fixed=raw[raw.assay.isin(ass)]
  groups={a:a for a in ass}
  for fold,g in fixed.groupby('fold'):
   x=add_common(g,groups,groups)
   for rate in [.05,.1,.2]:
    random.append(dict(panel=panel,fold=fold,rate=rate,**random_expect(x,rate)))
    for arm in arms+['general_BM','general_BAM','general_B','general_BA']:
     for policy,sel in zip(['rank','spread'],allocate(x,arm,rate)):
      out.append(dict(panel=panel,fold=fold,arm=arm,policy=policy,rate=rate,**extra(sel)))
      if rate==.1:
       allsets.append(sel[['fold','assay','key','brd','scaffold','y','rk']].assign(panel=panel,arm=arm,policy=policy))
 z=pd.DataFrame(out);z.to_csv(w/'broad_folds.csv',index=False)
 merged=pd.concat(allsets,ignore_index=True)
 merged.to_csv(w/'broad_slate.csv.gz',index=False)
 stats=z.groupby(['panel','rate','arm','policy']).sum(numeric_only=True).drop(columns='fold')
 for (panel,arm,policy),x in merged.groupby(['panel','arm','policy']):
  assert x.groupby('scaffold').fold.nunique().max()==1
  assert x.groupby(x.key.str[:14]).fold.nunique().max()==1
  assert all(stats.loc[(panel,.10,arm,policy),k]==u for k,u in extra(x).items())
 stats.reset_index().to_csv(w/'broad_summary.csv',index=False)
 pd.DataFrame(random).groupby(['panel','rate']).sum().drop(columns='fold').reset_index().to_csv(w/'broad_random.csv',index=False)
 per=merged.groupby(['panel','arm','policy','assay']).agg(slots=('key','size'),hits=('y','sum')).reset_index()
 per.to_csv(w/'broad_assay_counts.csv',index=False)
 print(stats.reset_index().query("rate==.1 and arm in ['B','BM','BA','BAM','general_BM']").to_string(index=False))
if __name__=='__main__':main()
