from setup import *
def scores(y,a,b):
 # Difference in Brier error E[(p-y)^2], positive means larger error with morphology.
 def parts(s):
  m=s.mean(axis=-1);e=y.mean(axis=-1)
  return dict(mean=m,avg_bias_sq=(m-e)**2,spread=s.var(axis=-1),alignment=-2*((s-m[...,None])*(y-e[...,None])).mean(axis=-1),error=((s-y)**2).mean(axis=-1))
 c,d=parts(a),parts(b)
 out={key:d[key]-c[key] for key in c}
 out.update(rate=y.mean(axis=-1),baseline=c['mean'],augmented=d['mean'],baseline_brier=c['error'],augmented_brier=d['error'])
 out['rest']=out['spread']+out['alignment']
 assert np.allclose(out['error'],out['avg_bias_sq']+out['rest'])
 return out
def run():
 x=pd.read_csv(w/'linked.csv.gz');x=x[x.y.notna()].copy();rows=[]
 for (site,assay),g in x.groupby(['site','assay']):
  for b,m in [('B','BM'),('BA','BAM')]:
   rows.append(dict(site=site,assay=assay,arm=m,n=len(g),**scores(g.y.to_numpy(),g[b].to_numpy(),g[m].to_numpy())))
 r=pd.DataFrame(rows);save(r,'probability_by_assay.csv')
 out=r.drop(columns=['n','assay']).groupby(['site','arm']).mean().reset_index()
 prev=pd.read_csv(v/'brier_recheck.csv');prev=prev[prev.plan=='r14_full'].copy();prev['arm']=prev.contrast.str.split().str[0]
 chk=out.merge(prev,on=['site','arm'],validate='1:1')
 assert len(chk)==6 and np.allclose(chk.gain,-chk.error,atol=1.e-9)
 save(out,'probability_summary.csv')
 print(out[['site','arm','rate','baseline','augmented','error','avg_bias_sq','rest','spread','alignment']].round(4).to_string(index=False))
 print(r[(r.site=='FMP_U2OS')&(r.arm=='BM')][['assay','rate','baseline','augmented','error','avg_bias_sq','rest']].round(3).to_string(index=False))
 # Paired resampling across assay and imaging settings, using the same strict-test scaffolds.
 keys=sorted(x.scaffold.unique());n=len(keys);sc=dict(zip(keys,range(n)))
 rep=2000;rng=np.random.default_rng(20261217)
 weights=rng.multinomial(n,np.ones(n)/n,rep)
 logs=[];bag={}
 for site,d in x.groupby('site'):
  for b,m in [('B','BM'),('BA','BAM')]:
   diag=[]
   for assay,g in d.groupby('assay'):
    ww=weights[:,g.scaffold.map(sc)];ww=ww/ww.sum(1)[:,None]
    a,c,y=g[b].to_numpy(),g[m].to_numpy(),g.y.to_numpy()
    chg=ww@((c-y)**2-(a-y)**2);bias=(ww@(c-y))**2-(ww@(a-y))**2
    diag.append(np.stack([chg,bias,chg-bias],axis=1))
   bag[(site,m)]=np.mean(diag,axis=0)
 for arm in ['BM','BAM']:bag['FMP_U2OS_minus_FMP_HepG2',arm]=bag['FMP_U2OS',arm]-bag['FMP_HepG2',arm]
 for (site,m),mat in bag.items():
  for j,c in enumerate(['error','avg_bias_sq','rest']):
   lo,mid,hi=np.quantile(mat[:,j],[.025,.5,.975]);logs.append(dict(site=site,arm=m,component=c,low=lo,median=mid,high=hi,reps=rep))
 save(pd.DataFrame(logs),'probability_bootstrap.csv')
if __name__=='__main__':run()
