from setup import *
x=pd.read_csv(w/'pilot_repetitions.csv.gz')
out=[]
for site,g in x.groupby('site'):
 for a,m in [('B','BM'),('BA','BAM')]:
  pair=g[g.arm.eq(a)].merge(g[g.arm.eq(m)],on=['rep','n_eval','n_parent_cal','pilot_hits'],validate='1:1',suffixes=('_base','_morph'))
  assert len(pair)==500
  for label,dx in {'cost_hits':pair.reference_hits_morph-pair.net_hits_morph,'morph_minus_base_calibrated':pair.slope_brier_morph-pair.slope_brier_base,'calibrated_minus_raw':pair.slope_brier_morph-pair.raw_brier_morph,'shift_minus_raw':pair.shift_brier_morph-pair.raw_brier_morph,'cal_logloss_minus_raw':pair.slope_logloss_morph-pair.raw_logloss_morph}.items():
   out.append(dict(site=site,arm=m,contrast=label,mean=dx.mean(),p025=dx.quantile(.025),p975=dx.quantile(.975),fraction_lower=(dx<0).mean()))
r=pd.DataFrame(out);save(r,'paired_calibration.csv')
print(r[r.arm=='BM'].round(4).to_string(index=0))
d=pd.read_csv(w/'drug_membership.csv'); s=d[d.site.eq('FMP_U2OS')].copy()
s=s[(s.B+s.BM+s.BA+s.BAM+s.other_BM)>0]
s['status']=np.select([s.q.gt(0),s.follow],['有可报告效价','已复测，未取得可报告效价'],'未复测，效价未知')
s['change']=np.select([s.B.eq(1)&s.BM.eq(1),s.B.eq(1),s.BM.eq(1)],['两份名单共有','仅结构和计数','加入细胞形态后新增'],'仅其他对照入选')
s=s[['drug','change','status','q','B','BM','BA','BAM','other_BM','parent_key']].sort_values(['change','status','drug'])
print(s.loc[s.BM.eq(1)&s.B.eq(0)&s.q.gt(0),'drug'].tolist())
s.columns=['药物','与基础名单比较','复测结果','有可报告效价的RXR亚型数','结构与细胞数','加详细形态','加整体形态强度','同时加入两种形态指标','只用另外五项测定模型排序','标准化结构键']
for n in s.columns[4:9]:s[n]=s[n].map({1:'入选',0:'未入选'})
save(s,'U2OS_每种药只计一次_入选明细.csv')
a=pd.read_csv(w/'linked.csv.gz');u=a[a.rxr&a.site.eq('FMP_U2OS')]
b=u.groupby('parent_key').agg(compound=('Compound','first'),known=('usable','sum'),flag=('flag','max'),followed=('followed','max'),graded=('q_ok','sum'),n_active=('y','sum'),q_total=('Q','sum'))
save(b.groupby(['known','flag','followed','graded','n_active','q_total']).size().reset_index(name='n'),'coverage.csv')
print(b.groupby(['flag','followed']).agg({'known':['size','sum'],'graded':'sum','q_total':'sum'}))
