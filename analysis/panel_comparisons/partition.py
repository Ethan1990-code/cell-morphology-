from metrics import *
from math import comb
def eve():
 d=pd.read_csv(w/'conditional_random.csv')
 d=d[d.arm.isin(arms+['sim'])]
 table=d.groupby(['site','arm','unit']).agg(observed=('observed','first'),expected=('expected','mean'),chains_diff=('expected',lambda x:x.max()-x.min()),min_moves=('switches','min')).reset_index()
 table['excess']=table.observed-table.expected
 table.to_csv(w/'eve_conditional.csv',index=False)
 a=pd.read_csv(w/'eve_switches.csv.gz')
 arr=[];tie=[];summary=[]
 for site,x in a.groupby('site'):
  for m in arms+['general_BM','general_BAM','sim']:
   for assay,xx in x.groupby('assay'):
    z=np.sort(xx[m])[::-1];k=math.ceil(.1*len(z))
    tie.append(dict(site=site,assay=assay,arm=m,tied=z[k-1]==z[k]))
  for b,c in [('B','BM'),('BA','BAM')]:
   for key,z in x.groupby('key'):
    p=z[z.y.eq(1)]
    x0=p[b+'_selected'];x1=p[c+'_selected']
    if not (x0|x1).any():continue
    arr.append(dict(site=site,comparison=c+' vs '+b,key=key,name=z.drug.iloc[0],n_measured=len(z),n_positive=len(p),selected_before=z[b+'_selected'].sum(),selected_after=z[c+'_selected'].sum(),hits_before=x0.sum(),hits_after=x1.sum(),diff=int(x1.sum())-int(x0.sum()),gained='|'.join(p.assay[x1&~x0]),lost='|'.join(p.assay[x0&~x1]),retained='|'.join(p.assay[x0&x1])))
   for unit in ['hits','parents']:
    e=table.query('unit==@unit and site==@site').set_index('arm')
    summary.append(dict(site=site,comparison=c+' vs '+b,unit=unit,observed_diff=e.at[c,'observed']-e.at[b,'observed'],expected_diff=e.at[c,'expected']-e.at[b,'expected'],excess_diff=e.at[c,'excess']-e.at[b,'excess']))
 pd.DataFrame(arr).sort_values(['site','comparison','diff'],ascending=[True,True,False]).to_csv(w/'drug_switch_list.csv',index=False,encoding='utf-8-sig')
 pd.DataFrame(tie).to_csv(w/'ties.csv',index=False)
 pd.DataFrame(summary).to_csv(w/'eve_decomposition.csv',index=False)
 print('ties',pd.DataFrame(tie).groupby('arm').tied.sum().to_dict())
def broad():
 s=pd.read_csv(w/'broad_slate.csv.gz')
 raw=pd.read_csv(w/'broad_predictions.csv.gz')
 out=[]
 for (panel,arm,policy,fold),z in s.groupby(['panel','arm','policy','fold']):
  tasks=sorted(z.assay.unique());m=len(tasks)
  assert z.groupby('assay').size().nunique()==1
  pos=raw.loc[raw.fold.eq(fold)&raw.assay.isin(tasks)].groupby('key').y.sum().astype(int)
  n=z.groupby('key').size()
  exp_h=(pos.loc[n.index]*n/m).sum()
  exp_p=sum(1-comb(m-b,k)/comb(m,k) for b,k in zip(pos.loc[n.index],n))
  out.append(dict(panel=panel,arm=arm,policy=policy,fold=fold,observed=z.y.sum(),expected=exp_h,excess=z.y.sum()-exp_h,expected_parents=exp_p,parents=z[z.y==1].key.nunique()))
 e=pd.DataFrame(out)
 e.to_csv(w/'broad_conditional.csv',index=False)
 print(e.query('policy=="rank"').groupby(['panel','arm'])[['observed','expected','excess','expected_parents','parents']].sum().round(1).to_string())
if __name__=='__main__':
 eve()
 if (w/'broad_slate.csv.gz').exists():broad()
