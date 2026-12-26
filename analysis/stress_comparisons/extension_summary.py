from pathlib import Path
import numpy as np,pandas as pd
from sklearn.metrics import average_precision_score as ap
from summarize import hits
out=Path(__file__).resolve().parent
d=pd.read_csv(out/'evebio_extension_predictions.csv.gz')
rows=[];joint=[]
for site,t in d.groupby('site'):
 assays=sorted(t.assay.unique())
 # Equal-assay average, common resampled chemical scaffolds across all endpoints.
 rng=np.random.default_rng(12011)
 groups=sorted(t.scaffold.unique());idx={s:i for i,s in enumerate(groups)}
 counts=rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=2000)
 estimates={arm:[] for arm in ['BM','BAM']}
 for assay,g in t.groupby('assay'):
  w=counts[:,g.scaffold.map(idx).to_numpy()]
  assert (w.sum(axis=1)>0).all()
  y=g.y.to_numpy();row=dict(site=site,assay=assay,n=len(y),pos=int(y.sum()))
  for arm,base in [('BM','B'),('BAM','BA')]:
   x=g[arm].to_numpy();b=g[base].to_numpy();v=(y-b)**2-(y-x)**2
   boot=(w@v)/w.sum(axis=1); estimates[arm].append(boot)
   row.update({arm+'_gain':v.mean(),arm+'_lo':np.quantile(boot,.025),arm+'_hi':np.quantile(boot,.975),arm+'_delta_ap':ap(y,x)-ap(y,b),arm+'_hits10':hits(y,x,g.key.to_numpy(),.1),base+'_hits10':hits(y,b,g.key.to_numpy(),.1)})
  rows.append(row)
 for arm,b in [('BM','B'),('BAM','BA')]:
  tab=pd.DataFrame([r for r in rows if r['site']==site])
  joint.append(dict(site=site,arm=arm,assays=len(tab),compounds=t.key.nunique(),scaffolds=t.scaffold.nunique(),positive_point=(tab[arm+'_gain']>0).sum(),macro_gain=tab[arm+'_gain'].mean(),**dict(zip(['low','high'],np.quantile(np.mean(estimates[arm],axis=0),[.025,.975]))),median_delta_ap=tab[arm+'_delta_ap'].median(),hits_better=sum(tab[arm+'_hits10']>tab[b+'_hits10']),hits_equal=sum(tab[arm+'_hits10']==tab[b+'_hits10'])))
pd.DataFrame(rows).to_csv(out/'evebio_assay_results.csv',index=False)
pd.DataFrame(joint).to_csv(out/'evebio_macro_results.csv',index=False)
print(pd.DataFrame(joint).round(4).to_string(index=False))

