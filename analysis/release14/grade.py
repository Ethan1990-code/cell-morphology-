from inputs import *
G={'Active - Quantified (11pt)':'Q11','Active - Unquantified (11pt)':'U11','Active - Unquantified (3pt)':'U3','Inactive (11pt)':'I11','Inactive (3pt)':'I3','Likely Inactive (3pt)':'L3'}
def base():
 m=pd.read_csv(w/'frozen_assays.csv')
 s=pd.read_csv(w/'summary13.csv.gz',low_memory=False)
 d=pd.read_csv(w/'detail13.csv.gz',low_memory=False)
 cols=['Assay_ID','Compound_ID','Compound','Target_ID','Mode','Mechanism','Release']
 y=d.merge(s[cols+['Result','Frequency','Viability','OMax']],on=cols,validate='1:1')
 assert len(y)==len(s)==len(d) and y.Final_Category.eq(y.Result).all() and y.Frequency.eq(y.Frequency_Flag).all() and y.Viability.eq(y.Viability_Flag).all()
 y=y.merge(m[['Assay_ID','Target_ID','Mode','assay','Bundle_ID']],on=['Assay_ID','Target_ID','Mode','Bundle_ID'],validate='m:1')
 assert len(y)==len(s)
 y['grade']=y.Result.map(G)
 y['active']=y.grade.isin(['Q11','U11','U3'])
 y['Q']=y.grade.eq('Q11')
 y['flag']=y.Frequency|y.Viability
 y['usable']=~y.flag & y.grade.ne('L3')
 y['as_old']=y.active.astype(float).where(y.usable)
 c=pd.read_csv(w/'raw13_counts.csv');cp=c[c.Phase=='Profiling (11pt)']
 y=y.merge(cp.drop(columns='Phase'),on=['Assay_ID','Compound_ID'],how='left',validate='1:1')
 y=y.merge(c[c.Phase=='Screening (3pt)'][['Assay_ID','Compound_ID','n','levels']].rename(columns=dict(n='screen_n',levels='screen_levels')),on=['Assay_ID','Compound_ID'],how='left',validate='1:1')
 assert len(y)==18161 and y.grade.notna().all()
 assert (y.Q==y.pXC50_Modifier.eq('=')).all()
 print('11pt mismatch', (y.grade.isin(['I11','U11','Q11'])!=y.n.notna()).sum(),'11pt missing',y[y.Q].levels.isna().sum())
 y['q_ok']=y.Q&~y.flag
 return y
def rows(y):
 old,full=olddata()
 j=pd.read_csv(w/'dev_name_check.csv')
 units=pd.read_csv(t/'evebio_profiles/unit_partition_labels.csv')
 j=j.merge(units[['parent_key','partition','name']],left_on='key',right_on='parent_key',validate='1:1').drop(columns='parent_key')
 j['identity']=np.select([j.Compound_ID.isna(),j.key==j.key14,j.key.str[:14]==j.key14.str[:14]],['unmatched name','exact','connectivity only'],'different drug')
 un=j[j.identity!='exact'].copy()
 save(un,'identity_exceptions.csv')
 tab=j.merge(y,how='left',on=['Compound_ID','Compound'],validate='1:m')
 b=full[full.site=='FMP_U2OS'][['key','assay','y']].merge(tab,on=['key','assay'],how='left',validate='1:1')
 assert len(b)==2106 and b.Compound_ID.notna().all()
 b['conflict']=(b.y.notna()&b.active.ne(b.y))
 print('TEST all',b.groupby(['grade','Frequency','Viability']).y.value_counts(dropna=False).to_string())
 print('old and new status',pd.crosstab(b.y.fillna(-1),b.as_old.fillna(-1)), 'binary change incl flags',b.conflict.sum())
 print('old label exceptions',b[b.conflict | ((b.y==1)&b.flag)].groupby('Compound').size().sort_values(ascending=False).head(20))
 print('old missing categories',b[b.y.isna()].groupby(['grade','Frequency','Viability']).size().to_dict())
 save(b,'all_test_map.csv.gz')
 return b,old,full
def run(b,old,full):
 c=['key','assay','y'];out=[]; tables=[];allmiss=[]
 for source,frame in [('old',old),('all162',full)]:
  f=frame.drop(columns=['y']).merge(b,on=['key','assay'],validate='m:1')
  for site,x in f.groupby('site'):
   for before,after in [('B','BM'),('BA','BAM')]:
    tag='_selected' if source=='old' else '_sel'
    l=x[before+tag];r=x[after+tag]
    assert l.sum()==r.sum()==180
    for name,sel in [('before',l),('after',r),('both',l&r),('added',~l&r),('lost',l&~r)]:
     a=x[sel].copy()
     a['contrast']=after+' vs '+before;a['change']=name
     if name in ('added','lost','both') and source=='old':tables.append(a)
     h=a[a.y==1]
     check=dict(source=source,site=site,contrast=after+' vs '+before,change=name,n=len(a),old_hits=len(h),old_unknown=int(a.y.isna().sum()),new_active=int(a.active.sum()),conflicts=int(a.conflict.sum()),flags=int(a.flag.sum()),active_flags=int((a.flag&a.active).sum()),flag_q=int((a.flag&a.Q).sum()),q=int(a.Q.sum()),q_clear=int(a.q_ok.sum()),q_clear_drugs=a.loc[a.q_ok,'key'].nunique(),q_drugs=a.loc[a.Q,'key'].nunique(),old_hit_wrong=int(h.identity.eq('different drug').sum()),old_hit_exact=int(h.identity.eq('exact').sum()))
     for grade in G.values():check[grade]=int(h.grade.eq(grade).sum())
     check['old_q_flag']=int((h.Q&h.flag).sum());check['old_hit_flag']=int(h.flag.sum())
     check['q_strict11levels']=int((h.Q&h.levels.eq(11)).sum())
     check['pXC50_median']=h.loc[h.Q,'pXC50'].median()
     check['pXC50_clear_median']=h.loc[h.q_ok,'pXC50'].median()
     out.append(check)
 df=pd.DataFrame(out)
 save(df,'grade_counts.csv')
 allch=pd.concat(tables)
 save(allch,'old_combinations.csv.gz')
 focus=allch[(allch.y==1)&(allch.site=='FMP_U2OS')&(allch.contrast=='BM vs B')&(allch.change!='both')].copy()
 assert len(focus)==121 and focus.change.value_counts().to_dict()=={'added':79,'lost':42}
 save(focus,'focus121.csv')
 print(df.query("source=='old' and contrast=='BM vs B'")[['site','change','old_hits','Q11','U11','U3','old_q_flag','old_hit_flag','old_hit_exact','q_clear_drugs','q_drugs']].to_string(index=False))
 print(pd.crosstab([focus.change,focus.grade],focus.identity))
if __name__=='__main__':run(*rows(base()))
