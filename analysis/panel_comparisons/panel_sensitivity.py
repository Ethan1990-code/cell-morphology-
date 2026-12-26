"""Diagnostic after main readout. Match complete, equal-quota assay panels to Broad. All 286 triples, never selected by gain."""
from metrics import *
from itertools import combinations
a=pd.read_csv(w/'eve_predictions.csv.gz')
out=[]
for site,x in a.groupby('site'):
 fam=x.set_index('assay').family.to_dict()
 keys=sorted(x.key.unique())
 universe=sorted(x.assay.unique())
 arrays={arm:x.pivot(index='key',columns='assay',values=arm).loc[keys,universe].to_numpy() for arm in arms+['y']}
 for subset in [tuple(range(13)),*combinations(range(13),3)]:
  ass=[universe[i] for i in subset];count=len(ass)
  full=np.isfinite(arrays['y'][:,subset]).all(axis=1)
  y=arrays['y'][full][:,subset]
  k=math.ceil(len(y)/10)
  rec=dict(site=site,assays='|'.join(ass),tasks=count,n=len(y),slots=count*k,families=len(set(fam[u] for u in ass)),active_parents=int((y.sum(1)>0).sum()),multi=int((y.sum(1)>1).sum()))
  for arm in arms:
   scores=arrays[arm][full][:,subset]
   take_mask=np.argsort(np.argsort(-scores,axis=0,kind='stable'),axis=0,kind='stable')<k
   rec[arm+'_total']=(take_mask*y).sum()
   rec[arm+'_parents']=((take_mask*y).sum(1)>0).sum()
   rec[arm+'_reference']=(take_mask.sum(1)*y.mean(1)).sum()
   rec[arm+'_excess']=rec[arm+'_total']-rec[arm+'_reference']
  for b,c in [('B','BM'),('BA','BAM')]:
   for g in ['total','parents','reference','excess']:rec[c+'_d_'+g]=round(rec[c+'_'+g]-rec[b+'_'+g],6)
  out.append(rec)
df=pd.DataFrame(out);df.to_csv(w/'complete_sets.csv',index=False)
for k,g in df.groupby('site'):
 u=g[g.tasks==3]
 print(k,len(u),u.n.min(),u.n.max())
 for fam,h in [('all',u),('distinct',u[u.families==3]),('13',g[g.tasks==13])]:
  print(fam,len(h),[(i,round(h[i].mean(),3),int((h[i]>0).sum())) for i in ['BM_d_total','BM_d_reference','BM_d_excess','BM_d_parents']])

