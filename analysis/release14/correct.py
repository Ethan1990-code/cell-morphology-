from grade import base
from inputs import *
from map import parent
sys.path.insert(0,str(v))
from rebuild import predict,eu,arms,sites,threadpool_limits
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
def elig(y):
 rows=[]
 for a,h in y.dropna(subset=['y']).groupby('assay'):
  row=dict(assay=a);ok=True
  for part in ['development','strict_holdout']:
   r=h[h.partition==part];n=len(r);pos=int(r.y.sum());sc=r.scaffold.nunique()
   row.update({part+'_n':n,part+'_pos':pos,part+'_scaffolds':sc})
   ok=ok and min(pos,n-pos)>=20 and sc>=10
  rows.append(dict(**row,eligible=ok))
 return pd.DataFrame(rows)
def check170(u):
 a=pd.read_csv(e/'bundle_table.csv').dropna(subset=['Mode']); a['assay']=a.Target_ID+'_'+a.Mode
 target=pd.read_csv(t/'evebio_cross_assay_eligibility.csv')
 assert len(a)==len(target)==170 and set(a.assay)==set(target.assay)
 c=zcsv('compound_table');c['parent_key']=c.SMILES.map(parent)
 d=zcsv('summary_result_table',low_memory=False)
 # P00134 and P00235 retain assay IDs and mode. HCTR1 was respelled HCRTR1 in R14.
 assert set(a.loc[a.Target_ID=='HCTR1','Assay_ID'])=={'P00134','P00235'}
 a.loc[a.Target_ID=='HCTR1','Target_ID']='HCRTR1'
 d=d.merge(a[['Target_ID','Mode','Assay_ID','assay']],on=['Target_ID','Mode','Assay_ID'],validate='m:1')
 print('original 170 rows',len(d),'assays',d.assay.nunique(),flush=True)
 assert len(d)==170*1397 and not d.duplicated(['Compound_ID','assay']).any()
 d['y']=d.Result.str.startswith('Active - ').astype(float).where(~d.Frequency & ~d.Viability & d.Result.ne('Likely Inactive (3pt)'))
 d=d.merge(c[['Compound_ID','parent_key']],on='Compound_ID',validate='m:1').dropna(subset=['parent_key'])
 ids=d.groupby(['parent_key','assay']).y
 labels=ids.first().mask(ids.nunique()>1).reset_index()
 match=labels.merge(u.reset_index()[['parent_key','partition','scaffold']],on='parent_key',validate='m:1')
 q=elig(match);assert len(q)==170
 z=target.merge(q,on='assay',suffixes=('_old','_r14'))
 save(z,'eligibility170.csv')
 print('r14 eligible',q[q.eligible].assay.tolist(),flush=True)
 check=c[c.parent_key.isin(pd.read_csv(w/'dev_name_check.csv').key)]
 save(check,'official_parents.csv')
 print('matched',len(check),check.parent_key.nunique(),flush=True)
 return labels
def go():
 y=base();u=pd.read_csv(t/'evebio_profiles/unit_partition_labels.csv').query('all_hepg2_observed').set_index('parent_key',verify_integrity=True)
 j=pd.read_csv(w/'dev_name_check.csv');ex=pd.read_csv(w/'identity_exceptions.csv')
 keys=set(j.key);strict=set(j[j.key==j.key14].key);drop=set(ex[ex.identity=='different drug'].key)
 tasks=sorted(y.assay.unique()); old,full=olddata()
 assert len(keys)==361 and len(strict)==347 and len(drop)==3
 rel=check170(u); yy=rel[rel.parent_key.isin(strict)&rel.assay.isin(tasks)].pivot(index='parent_key',columns='assay',values='y')
 raw=y.merge(j[j.key.isin(strict)][['Compound_ID','key']],on='Compound_ID',validate='m:1').rename(columns={'key':'parent_key'})
 diff=raw[~np.isclose(raw.as_old,raw.apply(lambda r: yy.loc[r.parent_key,r.assay],axis=1),equal_nan=True)]
 assert len(raw)==347*13 and set(diff.Compound)=={'Omeprazole'}
 # Use original name AND parent for original-cohort analyses, never collapse esomeprazole into omeprazole.
 yy=raw.pivot(index='parent_key',columns='assay',values='as_old')
 q=raw.set_index(['parent_key','assay'])[['grade','Q','flag','q_ok','Compound','Compound_ID','levels','pXC50','as_old','Frequency','Viability','Assay_ID']]
 u0=u.loc[sorted(keys)]
 hist=u0[tasks].stack().rename('old_y').reset_index()
 hist.columns=['parent_key','assay','old_y']
 comp=q.join(hist.set_index(['parent_key','assay'])).reset_index().join(u[['partition','scaffold']],on='parent_key')
 save(comp,'identity_matched_labels.csv.gz')
 slots=old[old.site=='FMP_U2OS'].groupby('assay').B_selected.sum()
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 fs=[];S=[];C=[];M=[]
 for site in eu.SITES:
  d=np.load(t/'evebio_profiles'/(site+'_profiles.npz'))
  g=u.reindex(d['parent_key']).reset_index()
  ix=g.parent_key.isin(keys)&(d['observed_wells']>0)&((g.partition.eq('development')&(site in eu.DEVS))|(g.partition.eq('strict_holdout')&(site in sites)))
  h=g[ix].copy();h['site']=site;fs.append(h);C.append(d['C'][ix]);M.append(d['M'][ix])
  S.append(np.asarray([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in h.parent_smiles],dtype='float32'))
 f=pd.concat(fs,ignore_index=True);S,C,M=[np.vstack(m) for m in (S,C,M)]
 assert f.parent_key.nunique()==361 and len(f)==3*len(keys)
 dev=f.partition.eq('development');te=~dev
 for col in ['parent_key','scaffold','connectivity']:assert not set(f.loc[dev,col])&set(f.loc[te,col])
 predictions=[];support=[]
 for plan in ['archive','drop3','exact_test','exact_both','r14_exact']:
  keep={'archive':keys,'drop3':keys-drop,'exact_test':strict|set(f.loc[dev,'parent_key']),'exact_both':strict,'r14_exact':strict}[plan]
  m=f.parent_key.isin(keep)
  yf=f[tasks] if plan!='r14_exact' else yy.reindex(f.parent_key).reset_index(drop=True)
  yy0=f.loc[m,['parent_key','partition','scaffold']].join(yf).drop_duplicates('parent_key').melt(id_vars=['parent_key','partition','scaffold'],var_name='assay',value_name='y')
  sup=elig(yy0);support.append(sup.assign(plan=plan))
  res=[]
  for a in tasks:
   tr=np.flatnonzero(dev&m&yf[a].notna());ev=np.flatnonzero(te&m)
   pred=predict(S,C,M,np.zeros(M.shape[1]),tr,ev,yf[a].to_numpy(),eu.weights(f.iloc[tr]))
   pred=pred.assign(assay=a,site=f.site.to_numpy()[ev],parent_key=f.parent_key.to_numpy()[ev],scaffold=f.scaffold.to_numpy()[ev],y=yf[a].to_numpy()[ev],plan=plan)
   res.append(pred)
  out=pd.concat(res,ignore_index=True)
  if plan=='archive':
   chk=old.merge(out.dropna(subset=['y']).rename(columns={'parent_key':'key'}),on=['assay','key','site','scaffold','y'],validate='1:1',suffixes=('','_replay'))
   err=max((chk[a]-chk[a+'_replay']).abs().max() for a in arms)
   assert len(chk)==len(old)==5235 and err<1e-5
   print('archive max deviation',err)
  print(plan,len(keep),int(sup.eligible.sum()),'eligible',flush=True)
  predictions.append(out)
 z=pd.concat(predictions,ignore_index=True).join(q,on=['parent_key','assay'])
 save(z,'predictions_sensitivity.csv.gz')
 supp=pd.concat(support)
 save(supp,'eligibility13.csv')
 out=[]
 for (plan,site,assay),h in z.groupby(['plan','site','assay']):
  for pool in ['known_fixed','known_pct','all_fixed']:
   r=h if pool=='all_fixed' else h[h.y.notna()]
   k=int(slots[assay]) if pool!='known_pct' else int(np.ceil(.1*len(r)))
   for arm in arms:
    sel=r.nlargest(k,arm)
    assert len(sel)==k and r.nlargest(k+1,arm)[arm].iloc[-1]!=sel[arm].min()
    out.append(sel.assign(pool=pool,arm=arm))
 sl=pd.concat(out,ignore_index=True); save(sl,'selected_sensitivity.csv.gz')
 print('slates',len(sl))
 put('replay.json',dict(rows=len(chk),scores=4*len(chk),max_error=err,overlap_parent=0,overlap_scaffold=0,overlap_connectivity=0,seed=0))
if __name__=='__main__':
 with threadpool_limits(1):go()
