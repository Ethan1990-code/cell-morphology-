from pathlib import Path
import json, hashlib, zipfile, sys
import pandas as pd, numpy as np
w=Path(__file__).resolve().parent
v=w.parent/'release14'
p=w.parents[1]
q=w.parent/'panel_comparisons'
t=w.parent/'stress_comparisons'
src=p/'data/evebio_data_release14.zip'
arms=['B','BM','BA','BAM']; cols=['assay','parent_key']; ids=['Assay_ID','Compound_ID']
def get(f):return json.loads(f.read_text('utf-8-sig'))
def put(n,z):(w/n).write_text(json.dumps(z,ensure_ascii=False,indent=2,default=str),'utf8')
def ref(f):return dict(path=str(f.resolve()),sha256=hashlib.sha256(f.read_bytes()).hexdigest())
def save(d,n):d.to_csv(w/n,index=False,encoding='utf-8-sig',float_format='%.13g')
def prepare():
 snap=get(v/'snapshot.json')
 inp=[src]+[v/s for s in ['r14_predictions.csv.gz','r14_selected.csv.gz','r14_paired.csv.gz','raw13.csv.gz','no_conflict_predictions.csv.gz','r14_uncertainty.csv','methods.txt','r14_eligibility.csv','r14_rxr.csv','brier_recheck.csv']]
 for file in inp:assert ref(file) in snap['inputs']+snap['files'],str(file)
 assert ref(v/'progress.json')['sha256']=='b6b2ad94703b121f795fecc64aafe312d2a40ba39ee73c03e0b9c216ebd0313c'
 a=pd.read_csv(v/'r14_paired.csv.gz').query("partition=='strict_holdout'").copy()
 g=pd.read_csv(v/'r14_predictions.csv.gz')
 s=pd.read_csv(v/'r14_selected.csv.gz')
 assert len(g)==3*len(a)==4914 and len(s)==3360 and not a.duplicated(ids).any()
 assert not g.duplicated(cols+['site']).any() and a.parent_key.nunique()==a.Compound_ID.nunique()==182
 assert (a.groupby('Compound_ID').parent_key.nunique()==1).all()
 f=zipfile.ZipFile(src)
 original=pd.read_csv(f.open('detailed_result_table.csv'),low_memory=False)
 b=a.merge(original,on=ids,validate='1:1',suffixes=('','_source'))
 assert len(b)==len(a) and (b.Final_Category==b.Final_Category_source).all() and (b.Frequency==b.Frequency_Flag_source).all() and (b.Viability==b.Viability_Flag_source).all()
 assert (b.q_ok==(b.Final_Category_source.eq('Active - Quantified (11pt)')&~b.flag)).all()
 raw=pd.read_csv(v/'raw13.csv.gz').merge(a[ids],on=ids,validate='m:1')
 screen=raw[raw.Phase=='Screening (3pt)']
 prof=raw[raw.Phase=='Profiling (11pt)']
 one=screen.groupby(ids+['Concentration']).Activity.agg(['count','mean']).reset_index()
 assert len(one)==3*len(a) and one['count'].eq(2).all()
 measures=one.groupby(ids)['mean'].max().to_frame('screen_max')
 measures['screen_high']=one.sort_values('Concentration').groupby(ids)['mean'].last()
 measures['followed']=measures.index.isin(pd.MultiIndex.from_frame(prof[ids]))
 a=a.join(measures,on=ids)
 assert a.followed.eq(a.n.notna()).all() and a.followed.eq(a.grade.str.endswith('11')).all()
 assert a.q_ok.eq(a.Q & a.usable).all()
 a['rxr']=a.assay.str.startswith('RXR')
 a['screen_pct']=a.groupby('assay').screen_max.rank(pct=True)
 a['high_pct']=a.groupby('assay').screen_high.rank(pct=True)
 rx=a[a.rxr]
 assert rx.Bundle_ID.nunique()==1 and rx.groupby('parent_key').followed.nunique().max()==1
 assert rx.groupby('parent_key').flag.nunique().max()==1
 assert (rx.groupby('parent_key').size()==3).all()
 assert rx[rx.followed].parent_key.nunique()==43 and rx.Progressed.sum()==0
 diag=a.groupby('assay').agg(drugs=('parent_key','size'),use=('usable','sum'),flagged=('flag','sum'),scr_avail=('screen_max','count'),scr_summary=('Scr_Observed_Max','count'),followed=('followed','sum'),reported_progress=('Progressed','sum'),clean_quant=('q_ok','sum')).reset_index()
 save(diag,'data_checks.csv')
 x=g.merge(a[cols+ids+['screen_max','screen_high','followed','rxr','screen_pct','high_pct','Bundle_ID','usable','n','Progressed','Progression_Reason','Scr_Category_Simplified']],on=cols+ids,validate='m:1')
 assert len(x)==len(g) and x.y.notna().eq(x.usable).all()
 for pool,df in [('known_pct',x[x.usable]),('all_fixed',x)]:
  re=df.groupby(['site','assay']).usable.transform('sum')
  for arm in arms:
   sl=df[df.groupby(['site','assay'])[arm].rank(method='first',ascending=False)<=np.ceil(re*.1)]
   sf=s[(s.pool==pool)&(s.arm==arm)]
   assert len(sl)==len(sf)==420 and len(sl.merge(sf,on=ids+['site','parent_key'],validate='1:1'))==420
 save(x,'linked.csv.gz')
 put('inputs.json',dict(files=[ref(f) for f in inp],measured=len(a),initial_readings=len(screen),profile_readings=len(prof),historical_slate_checks=len(s),historical_scores=len(g)*4))
 print(diag.to_string(index=False))
if __name__=='__main__':prepare()
