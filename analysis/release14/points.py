from inputs import *
ids=set(pd.read_csv(w/'frozen_assays.csv').Assay_ID)
use=['Assay_ID','Compound_ID','Phase','Concentration','Activity','Plate_ID']
pieces=[]
for x in zcsv('observed_points_table',chunksize=350000,usecols=use):
 pieces.append(x[x.Assay_ID.isin(ids)].copy())
z=pd.concat(pieces,ignore_index=True)
print(z.Phase.value_counts(),z.shape,flush=True)
save(z,'raw13.csv.gz')
i=['Assay_ID','Compound_ID','Phase']
s=z.groupby(i).agg(n=('Activity','count'),levels=('Concentration','nunique'),plates=('Plate_ID','nunique'),cmin=('Concentration','min'),cmax=('Concentration','max'))
m=z.groupby(i+['Concentration']).Activity.agg(['mean','count'])
s['maxmean']=m['mean'].groupby(level=[0,1,2]).max()
s['minreps']=m['count'].groupby(level=[0,1,2]).min()
s['maxreps']=m['count'].groupby(level=[0,1,2]).max()
s=s.reset_index()
save(s,'raw13_counts.csv')
print(s.groupby(['Phase','n','levels','minreps','maxreps']).size().sort_values(ascending=False).head(12))
print(s.groupby(['Assay_ID','Phase']).size().unstack())

