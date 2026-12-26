from inputs import *
arms=['B','BM','BA','BAM']
def frames():
 sl=pd.concat([pd.read_csv(w/n) for n in ['selected_sensitivity.csv.gz','r14_selected.csv.gz']],ignore_index=True)
 zz=pd.concat([pd.read_csv(w/n) for n in ['predictions_sensitivity.csv.gz','r14_predictions.csv.gz']],ignore_index=True)
 supp=pd.read_csv(w/'eligibility13.csv')
 keep=supp[(supp.plan=='r14_exact')&supp.eligible].assay
 for i,z in enumerate([sl,zz]):
  sub=z[(z.plan=='r14_exact')&z.assay.isin(keep)].copy();sub['plan']='r14_overlap8'
  if i==0:sl=pd.concat([sl,sub],ignore_index=True)
  else:zz=pd.concat([zz,sub],ignore_index=True)
 return sl,zz
def summary(sl,zz):
 rows=[];plans=['plan','site','pool','arm']
 for lab,x in sl.groupby(plans):
  h=x[x.y.eq(1)];q=x[x.q_ok.eq(True)];y=x[x.Q.eq(True)]
  ids=x[x.Q.notna()]
  rows.append(dict(zip(plans,lab),slots=len(x),hits=len(h),positive_parents=h.parent_key.nunique(),pairs_without_y=x.y.isna().sum(),not_matched=x.Q.isna().sum(),q11_no_flag=len(q),q11_parents=q.parent_key.nunique(),q11_full_levels=q.levels.eq(11).sum(),q11_all=len(y),q11_all_drugs=y.parent_key.nunique(),q11_scaffolds=q.scaffold.nunique(),u11_clear=(x.grade.eq('U11')&x.flag.eq(False)).sum(),u3_clear=(x.grade.eq('U3')&x.flag.eq(False)).sum(),flagged=x.flag.eq(True).sum(),q_med=q.pXC50.median(),q_distinct_assays=q.assay.nunique()))
 df=pd.DataFrame(rows); save(df,'slate_summary.csv')
 new=sl[sl.plan=='r14_full'].copy()
 st=[]
 for (site,pool),f in new.groupby(['site','pool']):
  for a,b in [('B','BM'),('BA','BAM')]:
   f1=f[f.arm==a];f2=f[f.arm==b];cols=['parent_key','assay']
   c=f1[cols+['y','q_ok']].merge(f2[cols+['y','q_ok']],on=cols,how='outer',indicator=True,validate='1:1')
   add=c[c._merge=='right_only'];lost=c[c._merge=='left_only']
   xh=add.y_y.eq(1).sum();yh=lost.y_x.eq(1).sum()
   st.append(dict(site=site,pool=pool,contrast=b+' vs '+a,added=xh,lost=yh,gain=xh-yh,lower=xh-yh-lost.y_x.isna().sum(),upper=xh-yh+add.y_y.isna().sum(),q_added=add.q_ok_y.eq(True).sum(),q_lost=lost.q_ok_x.eq(True).sum()))
 save(pd.DataFrame(st),'r14_switch_bounds.csv')
 sel=new[new.pool=='known_pct']
 a=sel.assign(active=sel.y.eq(1),quant=sel.q_ok.eq(True)).groupby(['site','assay','arm'])[['active','quant']].sum().unstack()
 a.columns=['_'.join(k) for k in a.columns]; save(a.reset_index(),'r14_by_assay.csv')
 x=sel[sel.site.eq('FMP_U2OS')&sel.q_ok.eq(True)].groupby(['Compound','parent_key','arm']).size().unstack(fill_value=0).reset_index()
 x['change']=x.BM-x.B;x['change_stronger']=x.BAM-x.BA;save(x.sort_values('change',ascending=False),'r14_by_parent.csv')
 return df
def focus():
 x=pd.read_csv(w/'focus121.csv')
 assert x.Q.eq(x.pXC50_Modifier.eq('=')).all() and x.active.all() and len(x)==121
 x['方向']=x.change.map({'added':'新增命中','lost':'未保留的原命中'})
 x['证据']=x.grade.map({'Q11':'可报告效价','U11':'进入浓度测定，未定量','U3':'仅初筛活性'})
 x['身份']=x.identity.map({'exact':'同名且母体匹配','connectivity only':'仅连接关系一致，严格分析排除'})
 x['标记']=np.select([x.Frequency&x.Viability,x.Frequency,x.Viability],['多测定活性及细胞存活','多测定活性','细胞存活'],'无')
 x['报告效价pXC50']=x.pXC50.where(x.Q)
 x['实测浓度数']=x.levels.where(x.levels.notna(),x.screen_levels)
 x=x[['方向','Compound','Target_ID','Mode','证据','报告效价pXC50','标记','身份','实测浓度数','Compound_ID','Assay_ID','name','key','grade','B','BM']].sort_values(['方向','grade','Compound','Target_ID'])
 x.columns=['原名单变化','药物','靶点','测定方向','第14版证据','已报告pXC50','第14版警示','身份核对','相应阶段记录的不同浓度数','药物编号','测定编号','原图像药名','图像母体键','分级','原基础评分','原加入形态后评分']
 save(x,'原名单121条逐项核对.csv')
if __name__=='__main__':
 sl,z=frames();df=summary(sl,z);focus()
 print(df[(df.plan=='r14_full')][['site','pool','arm','slots','hits','positive_parents','pairs_without_y','q11_no_flag','q11_parents','q11_full_levels']].to_string(index=False))
