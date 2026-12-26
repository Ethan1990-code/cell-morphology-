from gallery import *
# One median across normalized well profiles per mapped sample. Exclude fields for image QC and explicit counts from the detailed representation.
v=w.parents[1]/'data/broad_inputs'
tasks=list(json.loads((v/'coverage.json').read_text())['0.9']['n_positives'])
b=pd.read_csv(w/'broad_crosswalk.csv')
assert b.exact.all() and b.key.is_unique and b.broad_sample.is_unique
b=b.dropna(subset=tasks).copy()
fields=['Metadata_broad_sample','Metadata_Well','Metadata_Plate','Metadata_Site_Count','Metadata_Count_Cells','Metadata_control_type','Metadata_mmoles_per_liter']
first=pd.read_csv(w/'sel.csv.gz',nrows=1)
cols=first.filter(regex='^Cells_|^Nuclei_|^Cytoplasm_').columns
cols=[s for s in cols if not any(q in s for q in ('Children','Object_Number','Parent','Location','Center','Count'))]
def read(i):
 f=data/key(i).split('/')[-1]
 if not f.exists():return None
 z=pd.read_csv(f,usecols=fields+cols,low_memory=False)
 nraw=len(z)
 z=z.drop_duplicates().copy()
 dup=z.Metadata_Well.duplicated(keep=False)
 z=z[~dup].copy()
 assert not z.Metadata_Well.duplicated().any() and str(z.Metadata_Plate.iloc[0])==i and z.Metadata_Plate.nunique()==1
 ok=z.Metadata_Site_Count.gt(0)&z.Metadata_Count_Cells.notna()
 neg=z.Metadata_control_type.eq('negcon')&ok
 n=int(neg.sum());assert n>=5
 cn=z.Metadata_Count_Cells/z.Metadata_Site_Count
 # Use count per imaged field. Scale only by solvent controls on this plate. Morphology values are already normalized in the gallery.
 z['zCount']=(cn-cn[neg].mean())/cn[neg].std()
 z=z[ok&z.Metadata_broad_sample.isin(set(b.broad_sample))]
 return z,dict(plate=i,n=len(z),controls=n,exact_dropped=nraw-len(dup),ambiguous_dropped=int(dup.sum()),hash=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size)
if __name__=='__main__':
 frames=[];logs=[]
 with cf.ThreadPoolExecutor(4) as pool:
  for part in pool.map(read,plates.Assay_Plate_Barcode):
   if part is not None:frames.append(part[0]);logs.append(part[1])
 z=pd.concat(frames,ignore_index=True)
 pd.DataFrame(logs).to_csv(w/'broad_manifest.csv',index=False)
 print('plates',len(logs), 'wells',len(z),'profiled IDs',z.Metadata_broad_sample.nunique(),len(cols),flush=True)
 z[fields+['zCount']].to_csv(w/'well_map.csv.gz',index=False)
 z=z.replace([np.inf,-np.inf],np.nan)
 gp=z.groupby('Metadata_broad_sample')
 conf=gp.Metadata_mmoles_per_liter.nunique()
 print('multiconc',sum(conf>1),'counts',gp.size().value_counts().to_dict(),flush=True)
 a=gp[cols+['zCount']].median()
 a['n_wells']=gp.size()
 a['stock_mM']=gp.Metadata_mmoles_per_liter.first()
 a=a.loc[conf<=1]
 u=b.merge(a,left_on='broad_sample',right_index=True,how='inner',validate='1:1')
 eu=pd.read_csv(w.parent/'stress_comparisons/evebio_profiles/unit_partition_labels.csv')
 keys=set(pd.read_csv(w.parent/'stress_comparisons/evebio_extension_predictions.csv.gz').key)
 u['seen_eu']=u.key.str[:14].isin(set(eu.parent_key.str[:14]))
 u['seen_162']=u.key.str[:14].isin({k[:14] for k in keys})
 print('base',len(u),'overlap EU',u.seen_eu.sum(),'162',u.seen_162.sum(),'class',u[tasks].sum().to_dict(),flush=True)
 u=u[~u.seen_eu].sort_values('brd').reset_index(drop=True)
 u.drop(columns=cols).to_csv(w/'broad_units.csv',index=False)
 np.savez_compressed(w/'broad_features.npz',keys=u.key.to_numpy(str),colnames=np.array(cols),M=u[cols].to_numpy(np.float32),C=u[['zCount']].to_numpy(float))
 print('final',len(u),u.scaffold.nunique(),u.key.str[:14].nunique(),u[tasks].sum().to_dict(),flush=True)
