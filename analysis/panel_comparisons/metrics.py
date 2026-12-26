from rebuild import *
import math
def take(x,arm,rate=.10):
 y=x.sort_values(['assay',arm,'key'],ascending=[True,False,True])
 return y[y.groupby('assay').cumcount() < np.ceil(y.groupby('assay').y.transform('size')*rate)].copy()
def metric(x):
 h=x[x.y.eq(1)]
 return dict(slots=len(x),selected=x.key.nunique(),hits=len(h),parents=h.key.nunique(),scaffolds=h.scaffold.nunique(),repeated=len(h)-h.key.nunique())
def random_expect(x,rate=.1):
 n=x.groupby('assay').y.transform('size')
 p=np.ceil(n*rate)/n
 def e(pos):return (1-(1-p[pos]).groupby(x.key[pos]).prod()).sum()
 return dict(slots=round(p.sum()),selected=e(x.y.notna()),hits=(p*x.y).sum(),parents=e(x.y.eq(1)))
def summarize(a,methods):
 rec=[];bs=[];ss=[];loo=[];changes=[]
 names=pd.read_csv(t/'evebio_profiles/unit_partition_labels.csv').set_index('parent_key').name.to_dict()
 for site,x in a.groupby('site'):
  for rate in [.05,.1,.2]:
   rec.append(dict(site=site,rate=rate,arm='random_expected',**random_expect(x,rate)))
   for arm in methods:
    sel=take(x,arm,rate)
    rec.append(dict(site=site,rate=rate,arm=arm,**metric(sel)))
    if rate!=.1: continue
    for ass,g in sel.groupby('assay'):
     ss.append(dict(site=site,assay=ass,arm=arm,**metric(g)))
    for bundle in x.group.unique().tolist()+['RAR_and_RXR']:
     short=sel[sel.family.ne('Retinoid')] if bundle=='RAR_and_RXR' else sel[sel.group.ne(bundle)]
     loo.append(dict(site=site,omit=bundle,arm=arm,**metric(short)))
  flagged=x.assign(drug=x.key.map(names))
  for arm in methods:
   flagged[arm+'_selected']=flagged.index.isin(take(x,arm).index)
  for left,right in [('B','BM'),('BA','BAM')]:
   before=flagged[left+'_selected'];after=flagged[right+'_selected']
   flagged[left+'_status']=np.select([before&after,before,after],['retained','lost','added'],'neither')
  changes.append(flagged)
 df=pd.DataFrame(rec)
 df.to_csv(w/'eve_summary.csv',index=False)
 pd.DataFrame(ss).to_csv(w/'eve_assays.csv',index=False)
 pd.DataFrame(loo).to_csv(w/'eve_leave_group.csv',index=False)
 pd.concat(changes).to_csv(w/'eve_switches.csv.gz',index=False)
 print(df[df.rate==.1][['site','arm','hits','parents','selected']].round(2).to_string(index=False))
def stability(x,methods,site):
 seed=20261217
 rng=np.random.default_rng(seed)
 x=x.sort_values(['assay','key']).reset_index(drop=True)
 keys,kn=pd.factorize(x.key,sort=True); sc,sn=pd.factorize(x.scaffold,sort=True)
 # Same scaffold draws reused for each method, assay and site. Recompute donor ranks from saved donor scores on each subset.
 allpred=pd.read_csv(w/'scores_all.csv.gz').query('site==@site')
 fam=x.set_index('assay').family.to_dict(); groups=x.set_index('assay').group.to_dict()
 keep=np.zeros((1000,len(sn)),bool)
 for i in range(len(keep)):keep[i,rng.choice(len(sn),int(.8*len(sn)),replace=False)]=1
 totals=np.zeros((len(methods),len(keep),len(kn)),np.int16)
 for assay,g in x.groupby('assay'):
  sub=keep[:,sc[g.index]]
  top=np.ceil(sub.sum(1)*.1).astype(int)
  y=g.y.to_numpy(int)
  for m,arm in enumerate(methods):
   if not arm.startswith('general_'):
    ords=np.argsort(-g[arm].to_numpy(),kind='stable')
    valid=sub[:,ords]
    mask=valid & (valid.cumsum(1)<=top[:,None])
    totals[m][:,keys[g.index][ords]]+=(mask*y[ords]).astype(np.int16)
   else:
    source=allpred.pivot(index='key',columns='assay',values=arm[8:]).loc[g.key]
    donors=[d for d in source if fam[d]!=fam[assay]]
    score=np.zeros_like(sub,dtype=float)
    for donor in donors:
     ar=source[donor].to_numpy()
     idx=np.argsort(ar,kind='stable')
     c=sub[:,idx].cumsum(axis=1)
     if np.unique(ar).size<len(ar):
      for val in np.unique(ar,return_counts=True)[0][np.unique(ar,return_counts=True)[1]>1]:
       tie=ar[idx]==val
       c=c.astype(float);c[:,tie]=c[:,tie][:,[-1]]-(sub[:,idx][:,tie].sum(axis=1,keepdims=True)-1)/2
     score[:,idx]+=c/sum(groups[donor]==groups[d] for d in donors)
    order=np.argsort(-np.where(sub,score,-1),axis=1,kind='stable')
    rows=np.arange(len(sub))[:,None]
    mask=np.zeros_like(sub);mask[rows,order]=np.arange(len(g))[None,:]<top[:,None]
    totals[m][:,keys[g.index]]+=(mask*y).astype(np.int16)
 rec=[]
 for b,a in [('B','BM'),('BA','BAM'),('general_BM','BM'),('general_BAM','BAM'),('general_BA','BAM'),('sim','BM')]:
  if b not in methods:continue
  for typ,z in [('pairs',totals),('parents',totals>0)]:
   d=z[methods.index(a)].sum(1)-z[methods.index(b)].sum(1)
   rec.append(dict(site=site,contrast=a+' vs '+b,unit=typ,low=np.quantile(d,.025),median=np.median(d),high=np.quantile(d,.975),positive=(d>0).mean(),equal=(d==0).mean(),negative=(d<0).mean()))
 return rec
if __name__=='__main__':
 a=pd.read_csv(w/'eve_predictions.csv.gz')
 if (w/'similarity.csv').exists():a=a.merge(pd.read_csv(w/'similarity.csv'),on=['assay','key','site'],validate='1:1')
 assert len(a)==5235
 methods=arms+['general_'+a for a in arms]+[k for k in ['structsim','sim'] if k in a]
 summarize(a,methods)
 pd.DataFrame([row for site,x in a.groupby('site') for row in stability(x,methods,site)]).to_csv(w/'stability.csv',index=False)
