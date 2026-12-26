"""Recalculate the main post-review comparisons from fixed predictions, without model fitting."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).parent
def load(name): return pd.read_csv(root/name)
def top(g,score,ids=('assay',)):
    y=g.sort_values([*ids,score,'key'],ascending=[True]*len(ids)+[False,True])
    b=y.groupby(list(ids))
    return y[b.cumcount() < np.ceil(b.y.transform('size')/10)]
X=load('compare_predictions.csv.gz')
F=load('linked.csv.gz')
rank14=load('matched_14_controls.csv')
P=load('probability_summary.csv')
H=load('same_140.csv')
draws=load('pilot_repetitions.csv.gz')
cal=load('calibration_summary.csv')
assert len(F)==4914 and len(X)==4035
for site,g in X.groupby('site'):
    assert len(g)==1345 and g.y.sum()==403 and g.q_ok.sum()==88 and g.key.nunique()==182 and g.scaffold.nunique()==180
    allpairs=F[F.site==site].rename(columns={'parent_key':'key'})
    obs=allpairs[allpairs.rxr].groupby('key').agg(profile=('followed','all'),flag=('flag','any'),grade=('q_ok','sum'),active=('y','sum'))
    assert obs.profile.sum()==43 and (obs.profile&~obs.flag).sum()==25
    assert obs.grade.sum()==51 and (obs.grade>0).sum()==22
    rx=g[g.rxr].copy()
    rx=rx[rx.groupby('key').assay.transform('size')==3]
    assert rx.key.nunique()==131
    for arm in ['B','BA','BM','BAM','sim','structsim']:
        sel=top(g,arm)
        for name,t in [('all9',sel),('RXR',sel[sel.rxr]),('other6',sel[~sel.rxr])]:
            h=H.query('site==@site and scope==@name and arm==@arm').iloc[0]
            a=t[t.y==1];q=t[t.q_ok]
            assert [len(t),t.key.nunique(),len(a),a.key.nunique(),len(q),q.key.nunique()]==[h.slots,h.selected,h.hits,h.active_parents,h.q,h.q_parents]
        ranks=rx.pivot(index='key',columns='assay',values=arm).rank().mean(axis=1)
        picks=ranks.sort_values(ascending=False,kind='stable').head(14).index
        assert (obs.loc[picks,'grade']>0).sum()==rank14.query('site==@site and arm==@arm').q_drugs.item()
        if site=='FMP_U2OS' and arm in ('B','BM'):
            print(site,arm,'active, distinct active, potency, distinct potency, 11 levels, RXR at 14:',int(sel.y.sum()),sel[sel.y==1].key.nunique(),sel.q_ok.sum(),sel[sel.q_ok].key.nunique(),(sel.q_ok&(sel.levels==11)).sum(),(obs.loc[picks,'grade']>0).sum())
        if arm in ('sim','structsim'):continue
        q=draws.query('site==@site and arm==@arm')
        t=cal.query('site==@site and arm==@arm').iloc[0]
        assert len(q)==500
        np.testing.assert_allclose(q[['raw_brier','shift_brier','slope_brier','net_hits','reference_hits']].mean(),[t.raw_brier,t.shift_brier,t.slope_brier,t.net,t.direct])
    for before,after in [('B','BM'),('BA','BAM')]:
        err=g.assign(e0=(g[before]-g.y)**2,e1=(g[after]-g.y)**2).groupby('assay')[['e0','e1']].mean()
        d=P.query('site==@site and arm==@after').iloc[0]
        np.testing.assert_allclose(err.mean(),[d.baseline_brier,d.augmented_brier])
        if site=='FMP_U2OS' and after=='BM':assert (err.e1>err.e0).all()
        print(site,after,'Brier change',round(d.error,5))
A=load('broad_predictions.csv.gz')
A=A[A.assay.isin(['221_693','234_707','269_747'])]
assert A.key.nunique()==14376 and A.scaffold.nunique()==1799
for arm in ['B','BM']:
    s=top(A,arm,('fold','assay'));hits=s[s.y.eq(1)]
    t=load('broad_summary.csv').query("arm==@arm and policy=='rank' and rate==0.1 and panel=='core'").iloc[0]
    assert (len(s),len(hits),hits.key.nunique())==(t.slots,t.hits,t.parents)
    print('Broad',arm,len(s),len(hits),hits.key.nunique())
print('All fixed-prediction comparisons above reproduced.')

