from pathlib import Path
import io,zipfile,json,hashlib,sys,re
import pandas as pd,numpy as np
w=Path(__file__).resolve().parent
p=w.parents[1]
v=w.parent/'panel_comparisons'
t=w.parent/'stress_comparisons'
e=p/'data/positive_controls_2026-09-08/EveBio'
src=p/'data/evebio_data_release14.zip'
def get(f):return json.loads(f.read_text('utf-8-sig'))
def put(n,z):(w/n).write_text(json.dumps(z,ensure_ascii=False,indent=2,default=str),'utf8')
def ref(f):return dict(path=str(f.resolve()),sha256=hashlib.sha256(f.read_bytes()).hexdigest())
def zcsv(n,**kwargs):return pd.read_csv(zipfile.ZipFile(src).open(n+'.csv'),**kwargs)
def save(x,n):x.to_csv(w/n,index=False,encoding='utf-8-sig',float_format='%.11g')
def olddata():
 old=pd.read_csv(v/'eve_switches.csv.gz')
 allc=pd.read_csv(v/'full_candidate_slates.csv.gz')
 origin=pd.read_csv(t/'evebio_extension_predictions.csv.gz')
 assert len(origin)==len(old)==5235 and len(allc)==6318
 keys=['assay','key','site','scaffold','y']
 chk=old.merge(origin,on=keys,validate='1:1',suffixes=['','_base'])
 assert len(chk)==len(old)
 for arm in ['B','BM','BA','BAM']:
  assert (chk[arm]-chk[arm+'_base']).abs().max()<1e-5
  assert (chk.groupby(['site','assay'])[arm+'_base'].rank(ascending=False,method='first').le(np.ceil(.10*chk.groupby(['site','assay']).key.transform('size')))==chk[arm+'_selected']).all()
 return old,allc
if __name__=='__main__':
 import pymupdf
 z=zipfile.ZipFile(src);assert z.testzip() is None
 doc=pymupdf.open(stream=z.read('methods.pdf'),filetype='pdf')
 (w/'methods.txt').write_text('\n'.join('---p'+str(i+1)+'---\n'+page.get_text() for i,page in enumerate(doc)),'utf8')
 print('pages',len(doc),'Release ZIP',ref(src))
 old,allc=olddata()
 b=pd.read_csv(e/'bundle_table.csv')
 b['assay']=b.Target_ID+'_'+b.Mode
 b=b[b.assay.isin(old.assay.unique())]
 m=zcsv('assay_table')
 m['assay']=m.Target_ID+'_'+m.Mode
 print('assays',len(b),len(m))
 print(m[m.assay.isin(b.assay)][['Assay_ID','assay','Mechanism','Release']].to_string(index=False))
 print(b[['Assay_ID','assay']].to_string(index=False))
 print(z.read('summary_result_doc.csv').decode('utf8'))
 print(z.open('observed_points_table.csv').readline())
 print(z.open('observed_points_table.csv').readlines(330)[:2])
 print('old columns',list(old),'full',list(allc))
 print(zcsv('compound_table').shape)
 save(b,'frozen_assays.csv')
