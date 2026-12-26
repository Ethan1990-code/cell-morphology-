from rebuild import *
def run():
 eu.HERE=eu.INTAKE=t/'evebio_profiles'
 # F uses the other arms, but the original similarity path depends only on S and M plus their foldwise similarity features.
 out=[]
 for a in sorted(pd.read_csv(w/'development.csv').assay):
  f,x=eu.load_data(a)
  tr=np.flatnonzero(f.partition.eq('development')&f.site.isin(eu.DEVS))
  te=np.flatnonzero(f.partition.eq('strict_holdout')&f.site.isin(sites))
  pr,sel=eu.predict_bundle(f,x,tr,te,'lr','replay/'+a)
  raw=eu.similarity(f.iloc[tr],f.iloc[te],{k:z[tr] for k,z in x.items()},{k:z[te] for k,z in x.items()})
  ds=f.iloc[te][['site','parent_key']].rename(columns={'parent_key':'key'})
  out.append(ds.assign(assay=a,sim=pr['similarity_natural'],structsim=raw[:,0]))
  print(a,flush=True)
 pd.concat(out).to_csv(w/'similarity.csv',index=False)
if __name__=='__main__':
 with threadpool_limits(1):run()
