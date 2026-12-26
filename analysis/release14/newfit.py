from correct import *
wd=w/'r14_profiles'
def go(sensitive=False):
 u=pd.read_csv(wd/'unit_partition_labels.csv').set_index('parent_key',verify_integrity=True)
 q=pd.read_csv(w/'r14_paired.csv.gz')
 tasks=sorted(q.assay.unique())
 assert len(tasks)==9 and len(u)==382
 prefix='r14_'
 if sensitive:
  prefix='no_conflict_'
  u=u[~u.name.isin(['OLEIC ACID','ARBACLOFEN'])]
  assert len(u)==380
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 fs=[];S=[];C=[];M=[];r=[]
 for site in eu.SITES:
  d=np.load(wd/(site+'_profiles.npz'))
  od=np.load(t/'evebio_profiles'/(site+'_profiles.npz'))
  shared,ix0,ix1=np.intersect1d(od['parent_key'],d['parent_key'],return_indices=True)
  assert np.array_equal(d['features'],od['features'])
  for col in ['M','C','observed_wells']:
   assert np.array_equal(od[col][ix0],d[col][ix1],equal_nan=True)
  r.append(dict(site=site,same_parents=len(shared),new_parents=len(d['parent_key'])-len(shared),observed=int((d['observed_wells']>0).sum())))
  g=u.reindex(d['parent_key']).reset_index()
  ix=(d['observed_wells']>0)&((g.partition.eq('development')&(site in eu.DEVS))|(g.partition.eq('strict_holdout')&(site in sites)))
  h=g[ix].copy();h['site']=site;fs.append(h);C.append(d['C'][ix]);M.append(d['M'][ix])
  S.append(np.asarray([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in h.parent_smiles],dtype='float32'))
 if not sensitive:save(pd.DataFrame(r),'profile_identity.csv')
 f=pd.concat(fs,ignore_index=True);S,C,M=[np.vstack(m) for m in (S,C,M)]
 assert len(f)==len(u)*3
 dev=f.partition.eq('development');te=~dev
 for col in ['parent_key','scaffold','connectivity']:assert not set(f.loc[dev,col])&set(f.loc[te,col])
 res=[]
 for a in tasks:
  tr=np.flatnonzero(dev&f[a].notna());ev=np.flatnonzero(te)
  pred=predict(S,C,M,np.zeros(M.shape[1]),tr,ev,f[a].to_numpy(),eu.weights(f.iloc[tr]))
  pred=pred.assign(assay=a,site=f.site.to_numpy()[ev],parent_key=f.parent_key.to_numpy()[ev],scaffold=f.scaffold.to_numpy()[ev],y=f[a].to_numpy()[ev],plan='r14_full')
  res.append(pred)
 z=pd.concat(res,ignore_index=True).merge(q[['parent_key','assay','grade','Q','flag','q_ok','Compound','Compound_ID','levels','pXC50','as_old','Frequency','Viability','Assay_ID']],on=['parent_key','assay'],validate='m:1')
 assert len(z)==(182-int(sensitive))*3*9 and np.allclose(z.as_old,z.y,equal_nan=True) and np.isfinite(z[arms]).all().all()
 save(z,prefix+'predictions.csv.gz')
 found=[]
 for (site,assay),h in z.groupby(['site','assay']):
  known=h.dropna(subset=['y']);k=int(np.ceil(len(known)/10))
  for pool,g in [('known_pct',known),('all_fixed',h)]:
   for arm in arms:
    assert g.nlargest(k+1,arm)[arm].iloc[-1]!=g.nlargest(k,arm)[arm].min()
    found.append(g.nlargest(k,arm).assign(pool=pool,arm=arm))
 sl=pd.concat(found,ignore_index=True);save(sl,prefix+'selected.csv.gz')
 print(sl[sl.pool=='known_pct'].groupby(['site','arm']).agg({'y':['size','sum'],'q_ok':'sum'}),flush=True)
if __name__=='__main__':
 with threadpool_limits(1):go('--sensitive' in sys.argv)
