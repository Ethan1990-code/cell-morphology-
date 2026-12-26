from setup import *
sys.path.insert(0,str(q))
from threadpoolctl import threadpool_limits
from rebuild import eu,sites,add_common
from metrics import take
def cal():
 import calibration
 d=pd.read_csv(w/'linked.csv.gz')
 d=d[d.usable].rename(columns={'parent_key':'key'})
 save(d,'eve_predictions.csv.gz')
 calibration.w=w
 calibration.main()
 z=pd.read_csv(w/'pilot_repetitions.csv.gz')
 assert len(z)==500*3*4 and z.groupby(['rep']).pilot_hits.nunique().max()==1
 z['change']=z.slope_brier-z.raw_brier; z['cost']=z.reference_hits-z.net_hits
 summary=[]
 for (site,arm),a in z.groupby(['site','arm']):
  assert len(a)==500
  r=dict(site=site,arm=arm)
  for name in ['change','cost','raw_brier','slope_brier','shift_brier','n_parent_cal']:
   r[name]=a[name].mean()
   r[name+'_lo'],r[name+'_hi']=np.quantile(a[name],[.025,.975])
  r['worse_fraction']=(a.change>0).mean()
  r['pilot_hits']=a.pilot_hits.mean();r['net']=a.net_hits.mean();r['direct']=a.reference_hits.mean()
  summary.append(r)
 save(pd.DataFrame(summary),'calibration_summary.csv')
def similar():
 eu.HERE=eu.INTAKE=v/'r14_profiles'
 out=[]
 for a in sorted(pd.read_csv(w/'linked.csv.gz').assay.unique()):
  f,X=eu.load_data(a)
  tr=np.flatnonzero(f.partition.eq('development')&f.site.isin(eu.DEVS))
  te=np.flatnonzero(f.partition.eq('strict_holdout')&f.site.isin(sites))
  assert not set(f.parent_key.iloc[tr])&set(f.parent_key.iloc[te]) and not set(f.scaffold.iloc[tr])&set(f.scaffold.iloc[te])
  pr,_=eu.predict_bundle(f,X,tr,te,'lr','replay/'+a)
  raw=eu.similarity(f.iloc[tr],f.iloc[te],{k:z[tr] for k,z in X.items()},{k:z[te] for k,z in X.items()})
  ds=f.iloc[te][['site','parent_key','y']].rename(columns={'parent_key':'key'})
  out.append(ds.assign(assay=a,sim=pr['similarity_natural'],structsim=raw[:,0]))
  print('replay',a,flush=True)
 extra=pd.concat(out)
 x=pd.read_csv(w/'linked.csv.gz').rename(columns={'parent_key':'key'})
 group=x.set_index('assay').Bundle_ID.to_dict()
 fam={a:'Retinoid' if a.startswith(('RXR','RAR')) else group[a] for a in group}
 z=add_common(x,fam,group).merge(extra,on=['site','assay','key','y'],validate='1:1')
 assert len(z)==len(extra)==4035
 save(z,'compare_predictions.csv.gz')
 out=[]
 for site,g in z.groupby('site'):
  for arm in arms+['general_B','general_BM','general_BA','general_BAM','sim','structsim']:
   chosen=take(g,arm)
   for groupname,r in [('all9',chosen),('RXR',chosen[chosen.rxr]),('other6',chosen[~chosen.rxr])]:
    pos=r[r.y==1];qu=r[r.q_ok]
    out.append(dict(site=site,arm=arm,scope=groupname,slots=len(r),selected=r.key.nunique(),hits=len(pos),active_parents=pos.key.nunique(),q=len(qu),q_parents=qu.key.nunique()))
 result=pd.DataFrame(out)
 save(result,'same_140.csv')
 print(result[(result.scope=='all9')&(result.site=='FMP_U2OS')].to_string(index=0))
if __name__=='__main__':
 with threadpool_limits(1):
  {'cal':cal,'similar':similar}[sys.argv[1]]()
