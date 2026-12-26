from gallery import *
def check(i):
 f=data/key(i).split('/')[-1]
 z=pd.read_csv(f,usecols=lambda x:x.startswith('Metadata_'),low_memory=False,dtype={'Metadata_Plate':str})
 du=z[z.duplicated(['Metadata_Well'],keep=False)]
 npairs=du.groupby('Metadata_Well',dropna=False).Metadata_broad_sample.nunique()
 return {'barcode':i,'n':len(z),'match':str(z.Metadata_Plate.iloc[0])==i,'plateid':str(z.Metadata_Plate.unique())[:32],'dup':len(du),'bad':int((npairs>1).sum()),'nunique':z.Metadata_Well.nunique(),'controls':int(z.Metadata_control_type.eq('negcon').sum())}
with cf.ThreadPoolExecutor(6) as pool:
 d=pd.DataFrame(pool.map(check,plates.Assay_Plate_Barcode))
d.to_csv(w/'checkplates.csv',index=False)
print(d.describe().to_string(),d[~d.match | d.dup.gt(0)].head(7).to_string(),flush=True)
