"""Pair both contexts for the same drug and endpoint. Cross-endpoint bootstrap shares draws."""
from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
data=pd.read_csv(out/'evebio_extension_predictions.csv.gz')
a=data.query("site=='FMP_HepG2'").set_index(['assay','key','scaffold','y']).sort_index()
b=data.query("site=='FMP_U2OS'").set_index(a.index.names).sort_index()
assert a.index.equals(b.index) and a.index.is_unique
groups=sorted(data.scaffold.unique())
rng=np.random.default_rng(2718)
draw=rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=2000)
gindex={s:i for i,s in enumerate(groups)}
contrasts=[]; summaries=[]
for arm,base in [('BM','B'),('BAM','BA')]:
 vals=[];boots=[]
 for assay,he in a.groupby(level='assay'):
  u=b.loc[he.index]; y=he.index.get_level_values('y').to_numpy()
  differences=((u[base]-y)**2-(u[arm]-y)**2)-((he[base]-y)**2-(he[arm]-y)**2)
  w=draw[:,he.index.get_level_values('scaffold').map(gindex).to_numpy()]
  boot=(w@differences.to_numpy())/w.sum(axis=1)
  vals.append(differences.mean());boots.append(boot)
  contrasts.append([arm,assay,len(y),vals[-1],*np.quantile(boot,[.025,.975])])
 summaries.append([arm,'equal-assay mean',len(vals),np.mean(vals),*np.quantile(np.mean(boots,axis=0),[.025,.975])])
pd.DataFrame(contrasts+summaries,columns=['model','assay','units','difference_in_gain_U2OS_minus_HepG2','lower','upper']).to_csv(out/'evebio_paired_context.csv',index=False)
bias=[]
for (site,assay),rows in data.groupby(['site','assay']):
 for arm in ['B','BM','BA','BAM']:
  err=rows[arm]-rows.y
  bias.append([site,assay,arm,len(rows),rows.y.mean(),rows[arm].mean(),err.mean(),err.mean()**2,err.var(ddof=0),np.mean(err**2)])
  assert abs(np.mean(err**2)-err.mean()**2-err.var(ddof=0))<1e-12
q=pd.DataFrame(bias,columns=['site','assay','arm','n','prevalence','mean_prediction','mean_error','squared_mean_error','centered_error_variance','brier'])
q.to_csv(out/'evebio_probability_diagnostic.csv',index=False)
print(summaries)
print(q.groupby(['site','arm'])[['prevalence','mean_prediction','mean_error','squared_mean_error','brier']].mean().round(4))

