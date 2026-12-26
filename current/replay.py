"""Check archived screening lists. Usage: python replay.py path/to/Additional_file_3.zip"""
import hashlib, io, json, sys, zipfile
from pathlib import Path
import pandas as pd
from math import ceil
folder=Path(__file__).resolve().parent
src=Path(sys.argv[1])
archive=zipfile.ZipFile(src)
meta={'archive_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'members':{}}
def get(k):
    data=archive.read(k)
    meta['members'][k]=hashlib.sha256(data).hexdigest()
    return pd.read_csv(io.BytesIO(data),compression='gzip' if k.endswith('.gz') else None)
stress=get(next(k for k in archive.namelist() if k.endswith('v2/scored_predictions.csv')))
stress=stress.query("family=='lr' and site=='USC_HepG2'").copy()
stress['gain']=(stress.B-stress.y)**2-(stress.F-stress.y)**2
for part,g in stress.groupby('partition'):
    meta[part]=dict(n=g.parent_key.nunique(),scaffolds=g.scaffold.nunique(),assays=g.groupby('assay').size().to_dict(),gain=g.groupby('assay').gain.mean().mean())
ev=get('current/compare_predictions.csv.gz')
br=get('current/broad_predictions.csv.gz')
sl=get('current/broad_slate.csv.gz').query("panel=='core' and policy=='rank'")
br=br[br.assay.isin(sl.assay)]
ev_null=get('current/r14_reassignment.csv').query("measure=='y'")
br_null=get('current/broad_conditional.csv').query("panel=='core' and policy=='rank'")
tables=[];membership=[];lists=[]
for site in ['FMP_U2OS','FMP_HepG2','USC_HepG2','Broad']:
    broad=site=='Broad'
    pool=br if broad else ev[ev.site==site]
    assert not pool.duplicated(['key','assay']).any()
    arms={}
    for arm in ['B','BM']:
        chosen=[]
        for _,g in pool.groupby(['fold','assay'] if broad else ['assay']):
            k=ceil(len(g)/10)
            u=g.sort_values([arm,'key'],ascending=[False,True])
            if u.iloc[k-1][arm]==u.iloc[k][arm]:
                meta.setdefault('boundary_ties',[]).append([site,arm,str(_)])
            chosen.append(u.iloc[:k])
        t=pd.concat(chosen)
        assert len(t)==(4320 if broad else 140)
        if broad:
            expected=sl[sl.arm==arm]
            assert set(zip(t.key,t.assay))==set(zip(expected.key,expected.assay))
            assert abs(t.key.map(br.groupby('key').y.mean()).sum()-br_null.query('arm==@arm').expected.sum())<1e-6
        arms[arm]=t
        lists.append(t[['assay','key','y']+([] if broad else ['q_ok'])].assign(source=site,model=arm))
    for target in (['y'] if broad else ['y','q_ok','rxr_q']):
        def active(t):
            if target=='rxr_q':return t[t.rxr & t.q_ok]
            return t[t[target]==1]
        a,b=arms.values()
        x,y=active(a),active(b)
        left,right=set(x.key),set(y.key)
        for k in sorted(left|right):
            membership.append([site,target,k,int(k in left),int(k in right),int(k in set(a.key)),int(k in set(b.key))])
        delta=None
        if target=='y':
            null=br_null.groupby('arm').expected.sum() if broad else ev_null[ev_null.site==site].groupby('arm').expected.mean()
            delta=null['BM']-null['B']
        tables.append([site,target,a.key.nunique(),b.key.nunique(),len(x),len(y),len(left),len(right),len(left&right),len(right-left),len(left-right),len(x)-len(left),len(y)-len(right),len(y)-len(x),delta,len((right-left)&set(a.key)),len((left-right)&set(b.key))])
summary=pd.DataFrame(tables,columns='site measure tested_B tested_BM hits_B hits_BM distinct_B distinct_BM shared gained lost repeat_B repeat_BM delta reassigned gained_tested_B lost_tested_BM'.split())
summary.to_csv(folder/'overlap.csv',index=False)
pd.DataFrame(membership,columns='site measure key hit_B hit_BM selected_B selected_BM'.split()).to_csv(folder/'membership.csv',index=False)
pd.concat(lists).to_csv(folder/'lists.csv',index=False)
(folder/'inputs.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
print(summary.round(3).to_string(index=False))
print(meta['new_entity_seen_scaffold'],meta['strict_holdout'],meta.get('boundary_ties',[]))
