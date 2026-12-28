"""Reproduce Figures 1 to 6 and S6 from fixed results."""
import io,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import average_precision_score
from matplotlib.patches import FancyBboxPatch
import sys
root=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else root
out.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':'#758891','pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'xtick.major.size':2.5,'ytick.major.size':2.5,'text.color':'#1D303B','axes.labelcolor':'#1D303B','xtick.color':'#1D303B','ytick.color':'#1D303B'})
blue,teal,orange,grey,purple='#235F91','#087B73','#B75420','#667781','#795397'
def src(f):
 return pd.read_csv(root/('Figure_'+f+'.csv'))
def save(fig,n):
 import re
 fig.savefig(out/f'Figure_{n}.pdf',facecolor='white')
 fig.savefig(out/f'Figure_{n}.svg',facecolor='white')
 fig.savefig(out/f'Figure_{n}.tiff',facecolor='white',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 svg=out/f'Figure_{n}.svg'
 svg.write_bytes(re.sub(br'<!DOCTYPE svg PUBLIC[^>]+>',b'',svg.read_bytes()))
 fig.savefig(out/f'Figure_{n}.png',facecolor='white',dpi=300)
 plt.close(fig)
def head(ax,k,title):
 ax.set_title(k+'   '+title,loc='left',pad=9,fontsize=9.5,weight='bold')
def zero(ax):ax.axvline(0,lw=.7,color='#85939A',ls='--',zorder=0)
def one():
 z=src('1_a').set_index('partition').n
 u=pd.read_csv(root/'panel.csv').iloc[0]
 v=src('2_predictions')
 assert z.sum()==576 and v.parent_key.nunique()==117 and u.assays==9
 f=plt.figure(figsize=(6.5,4.24));ax=f.add_axes([0,0,1,1]);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
 def txt(x,y,s,size=8.5,h='center',**kw):ax.text(x,y,s,fontsize=size,ha=h,va='center',**kw)
 def box(x,y,w,h,s,c):
  ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0.003,rounding_size=0.012',facecolor='#F6F9FA',edgecolor=c,lw=.9))
  txt(x,y,s,8.4,linespacing=1.28)
 def arrow(a,b):ax.annotate('',b,a,arrowprops={'arrowstyle':'->','lw':.85,'color':grey})
 txt(.02,.955,'a   Tox21 compounds by prior chemical history',10,'left',weight='bold')
 txt(.5,.872,f'{z.sum()} labeled parent compounds',9,weight='bold',color=blue)
 for x,k,t,c in [(.17,'development','Development',grey),(.5,'strict_holdout','New scaffold',blue),(.83,'new_entity_seen_scaffold','New compound, known scaffold',grey)]:
  arrow((.5,.84),(x,.777));box(x,.703,.308,.127,f'{t}\n{z[k]} compounds',c)
 common=len(set(v[v.assay=='SR-ARE'].parent_key)&set(v[v.assay=='SR-MMP'].parent_key))
 txt(.5,.593,f"Strict tests: SR-ARE (n = {(v.assay=='SR-ARE').sum()}) and SR-MMP (n = {(v.assay=='SR-MMP').sum()})")
 txt(.5,.541,f'{common} compounds in both assays, {v.parent_key.nunique()} in at least one ({v.scaffold.nunique()} scaffolds)',8.6,weight='bold')
 txt(.02,.449,'b   Laboratory and cell line comparisons',10,'left',weight='bold')
 box(.184,.30,.322,.17,'Model development\nFMP, IMTM and MEDINA\nHepG2',grey)
 for yy,s,c in [(.368,'External test     USC  ·  HepG2',blue),(.233,'Paired test     FMP  ·  HepG2 and U2OS',teal)]:
  arrow((.35,.30),(.437,yy));box(.704,yy,.51,.094,s,c)
 txt(.02,.125,'c   Post hoc receptor analysis, EvE Bio release 14',10,'left',weight='bold')
 txt(.5,.05,f'170 assay modes screened      {int(u.assays)} eligible modes      {int(u.compounds)} test compounds      {int(u.scaffolds)} scaffolds',8.5,weight='bold',color=teal)
 save(f,1)
def two():
 f,axs=plt.subplots(2,2,figsize=(6.5,5.83));f.subplots_adjust(left=.102,right=.973,bottom=.185,top=.936,wspace=.37,hspace=.78)
 a,b,c,d=axs.flat;head(a,'a','Probability error at USC');head(b,'b','Brier gain at USC')
 tab=src('2_a');est=src('2_b');curves=src('2_cd');v=src('2_predictions')
 palette=[blue,teal,orange,purple];names=['Structure + count','Morphology only','Selected fusion','Adapted similarity comparator']
 for assay,shape,ls,ax,k in [('SR-ARE','o','-',c,'c'),('SR-MMP','s','--',d,'d')]:
  df=tab[tab.assay==assay].set_index('model')
  y=df.loc[['B','M','F'],'brier']
  a.plot(range(3),y,ls,color=grey,lw=.9)
  a.scatter(range(3),y,marker=shape,c=palette[:3],s=23,zorder=4)
  a.text(2.11,y.iloc[-1],assay,va='center',size=7.6)
  head(ax,k,assay+' ranking');dv=v[v.assay==assay]
  for i,m in enumerate(['B','M','F','similarity_natural']):
   lines=curves[(curves.assay==assay)&(curves.model==m)]
   ap=average_precision_score(dv.y,dv[m]); assert len(lines)>0
   ax.step(lines.recall,lines.precision,where='post',lw=1.1,color=palette[i],linestyle=['-','--','-','-.'][i],label=f'{names[i]} ({ap:.3f})')
  ax.axhline(dv.y.mean(),ls=':',lw=.8,color=grey)
  ax.set(xlabel='Recall',ylabel='Precision',xlim=(-.01,1.01),ylim=(0,1.035))
  ax.legend(loc='upper left',bbox_to_anchor=(-.03,-.295),fontsize=7.3,handlelength=1.8,borderaxespad=0,labelspacing=.22)
 a.set(ylabel='Brier score',xlim=(-.25,2.96),ylim=(.10,.23));a.set_xticks(range(3),['Structure\n+ count','Morphology\nonly','Selected\nfusion'],fontsize=7.6)
 zero(b)
 for fam,dy,mark,col,name in [('lr',.095,'o',orange,'Logistic regression'),('rf',-.095,'s',grey,'Random forest')]:
  e=est[est.family==fam].set_index('assay').loc[['SR-ARE','SR-MMP','Two-endpoint mean']]
  b.errorbar(e.gain,np.array([2,1,0])+dy,xerr=[e.gain-e.low,e.high-e.gain],fmt=mark,color=col,ms=4,lw=1,capsize=2,label=name)
 b.set(xlim=(-.022,.09),ylim=(-.45,2.48),xlabel='Baseline minus fusion')
 b.set_yticks([2,1,0],['SR-ARE','SR-MMP','Mean'],fontsize=7.5);b.legend(loc='upper center',bbox_to_anchor=(.50,-.30),fontsize=7.6,ncol=1,borderaxespad=0)
 save(f,2)
def three():
 f=plt.figure(figsize=(6.5,4.64));a=f.add_axes([.11,.425,.35,.49]);b=f.add_axes([.616,.425,.35,.49]);c=f.add_axes([.18,.095,.76,.157])
 head(a,'a','Mean gain at FMP');head(b,'b','Individual compounds');head(c,'c','Paired change in mean gain')
 t=src('S6_a');v=src('S6_b');q=src('S6_paired_contrast').set_index('assay')
 a.axhline(0,color=grey,ls='--',lw=.65);zero(b);zero(c)
 b.axhline(0,color=grey,ls='--',lw=.65);b.plot([-.73,.73],[-.73,.73],ls=':',color=grey,lw=.75)
 for i,(ep,col,mark) in enumerate([('SR-ARE',orange,'o'),('SR-MMP',teal,'s')]):
  e=t[t.assay==ep].sort_values('site');vv=v[v.assay==ep];d=q.loc[ep]
  a.errorbar(np.arange(2)+(i-.5)*.065,e.gain,yerr=[e.gain-e.low,e.high-e.gain],marker=mark,color=col,ms=4,lw=1.15,capsize=3,label=ep)
  b.scatter(vv.FMP_HepG2,vv.FMP_U2OS,c=col,marker=mark,s=9,alpha=.62,linewidth=0)
  assert abs((vv.FMP_U2OS-vv.FMP_HepG2).mean()-d.point)<1e-6
  c.errorbar(d.point,1-i,xerr=[[d.point-d.low],[d.high-d.point]],fmt=mark,color=col,capsize=3,lw=1.35,ms=4.8)
  c.text(.007,1-i,f'{(vv.FMP_U2OS<vv.FMP_HepG2).sum()}/{len(vv)} declined',va='center',size=8)
 a.set_xticks([0,1],['HepG2','U2OS']);a.set(ylabel='Brier gain',xlim=(-.30,1.29),ylim=(-.05,.08));a.legend(fontsize=7.5,loc='upper right')
 b.set(xlim=(-.73,.73),ylim=(-.73,.73),xlabel='Gain with HepG2',ylabel='Gain with U2OS')
 c.set_yticks([1,0],['SR-ARE','SR-MMP']);c.set(xlim=(-.117,.045),ylim=(-.63,1.60),xlabel='Brier gain with U2OS minus gain with HepG2');c.set_xticks([-.10,-.08,-.06,-.04,-.02,0])
 save(f,'S6')
sites=['FMP_U2OS','FMP_HepG2','USC_HepG2']
names=['FMP–U2OS','FMP–HepG2','USC–HepG2']
a_names=['PPARα','PXR','RARγ','RORα','RORβ','SF1','RXRα','RXRβ','RXRγ']
def lab(s):
 return s.split('_')[0].replace('a','α').replace('b','β').replace('g','γ')
def csv(n):return pd.read_csv(root/(n+'.csv'))
def tidy(ax):
 ax.spines[['left','top','right']].set_visible(False)
 ax.tick_params(axis='y',length=0,pad=5)
 ax.set_axisbelow(True);ax.grid(axis='x',color='#DDE4E7',lw=.45)
def keys(f):
 for x,c,m,l in [(.155,blue,'s','Structure + count'),(.538,teal,'o','Structure + count + morphology')]:
  f.text(x,.961,l,va='center',fontsize=8.5)
  f.add_artist(plt.Line2D([x-.024],[.961],marker=m,color=c,ms=5,transform=f.transFigure))
def five():
 z=csv('same_140').query("scope=='all9' and site=='FMP_U2OS'").set_index('arm')
 f=plt.figure(figsize=(6.5,5.25))
 keys(f)
 a=f.add_axes([.265,.635,.69,.225]);head(a,'a','Across nine assays, 140 tests');tidy(a)
 for j,k in enumerate(['hits','active_parents','q','q_parents']):
  for i,(arm,c) in enumerate(zip(['B','BM'],[blue,teal])):
   val=z.loc[arm,k];y=3-j+.175-i*.35
   a.barh(y,val,height=.29,color=c);a.text(val+1.4,y,str(val),va='center',fontsize=7.8)
 a.xaxis.grid(False);a.set_yticks(range(4),['Compounds with potency','Pairs with potency','Distinct active compounds','Active pairs'][::1]);a.set_xlim(0,90);a.set_xticks(range(0,91,15))
 d=csv('r14_by_assay').query("site=='FMP_U2OS'").copy();d.index=d.assay.map(lab);d=d.loc[a_names]
 for j,(col,h) in enumerate([('active','Active pairs'),('quant','Pairs with recorded potency')]):
  a=f.add_axes([.115+j*.495,.09,.353,.415]);tidy(a);head(a,'bc'[j],h)
  a.axhspan(-.5,2.5,fc='#EDF5F4',zorder=-2)
  for y,(x1,x2) in enumerate(d[[col+'_B',col+'_BM']].values[::-1]):
   a.plot([x1,x2],[y+.12,y-.12],color='#9BAAB0',lw=1.1)
   a.scatter(x1,y+.12,c=blue,s=17,marker='s',zorder=3)
   a.scatter(x2,y-.12,c=teal,s=19,edgecolor='white',lw=.35,zorder=4)
  a.set_yticks(range(9),a_names[::-1]);a.set_ylim(-.55,8.55);a.set_xticks([0,3,6,9,12,15]);a.set_xlim(-.55,15.45);a.set_xlabel('Compound–assay pairs')
 save(f,4)
def six():
 z=csv('matched_14_controls');g=csv('r14_same_budget').query("pool=='complete' and arm=='other_BM'")
 z=pd.concat([z,g]).pivot(index='arm',columns='site',values='q_drugs').loc[['B','BA','BM','BAM','other_BM','sim'],sites]
 f=plt.figure(figsize=(6.5,4.55));a=f.add_axes([.302,.54,.664,.32])
 head(a,'a','Compounds with recorded potency (14 selected)')
 a.imshow(z,cmap=mpl.colors.LinearSegmentedColormap.from_list('shade',['#F2F6F9','#06695F']),vmin=3,vmax=12,aspect='auto')
 a.set_yticks(range(6),['Structure + count','+ overall response','+ detailed morphology','+ both image measures','Other receptor models','Combined similarity'])
 a.set_xticks(range(3),names);a.tick_params(length=0,pad=5)
 for s in a.spines.values():s.set_visible(False)
 for (r,c),x in np.ndenumerate(z.values):a.text(c,r,str(x),ha='center',va='center',color='white' if x>=9 else '#142F40',weight='bold',fontsize=9)
 a.set_yticks(np.arange(.5,5,1),minor=True);a.set_xticks([.5,1.5],minor=True);a.grid(which='minor',color='white',lw=1.4);a.tick_params(which='minor',length=0)
 a=f.add_axes([.302,.13,.664,.242]);head(a,'b','Difference allowing for missing follow-up');tidy(a)
 y=np.arange(3)[::-1];b=csv('bounds').query("pool=='complete' and base=='B' and arm=='BM'").set_index('site').loc[sites]
 a.xaxis.grid(False);zero(a)
 for i,(_,r) in zip(y,b.iterrows()):
  a.plot([r.lower,r.upper],[i,i],lw=2.4,color='#849AA5',marker='|',ms=9)
  a.scatter(r.q_change,i,s=41,c=teal,zorder=5,edgecolor='white')
  a.text(r.q_change,i+.22,'+'+str(int(r.q_change)),ha='center',color=teal,weight='bold',fontsize=8)
 a.set_yticks(y,names);a.set_xlim(-1.6,9.7);a.set_ylim(-.37,2.67);a.set_xticks(range(-1,10));a.set_xlabel('Additional compounds with potency records')
 save(f,5)
def seven():
 z=csv('probability_by_assay').query("arm=='BM' and site=='FMP_U2OS'").copy();z.index=z.assay.map(lab);z=z.loc[a_names[::-1]]
 f=plt.figure(figsize=(6.5,5.1))
 for x,c,m,l in [(.05,blue,'s','Structure + count'),(.307,teal,'o','Structure + count + morphology'),(.746,orange,'|','Observed rate (a)')]:
  f.text(x,.961,l,va='center',fontsize=8.3)
  f.add_artist(plt.Line2D([x-.023],[.961],marker=m,color=c,ms=9 if m=='|' else 5,markeredgewidth=1.4 if m=='|' else 1,transform=f.transFigure))
 for j,(cols,h) in enumerate([(['baseline','augmented'],'Predicted and observed activity'),(['baseline_brier','augmented_brier'],'Probability error')]):
  a=f.add_axes([.11+.494*j,.478,.363,.365]);head(a,'ab'[j],h);tidy(a)
  for y,(x1,x2) in enumerate(z[cols].values):
   a.plot([x1,x2],[y,y],color='#B2BFC4',lw=1.25)
   a.scatter(x1,y,c=blue,s=18,marker='s',zorder=3);a.scatter(x2,y,c=teal,s=21,zorder=4)
  if j==0:a.scatter(z.rate,range(9),marker='|',s=92,c=orange,zorder=6,lw=1.45)
  a.set_yticks(range(9),z.index);a.set_ylim(-.55,8.55)
  a.set_xlabel('Mean probability' if not j else 'Brier score (lower is better)');a.set_xlim(0,max(z[cols].max().max()+.032,.5))
 a=f.add_axes([.286,.10,.67,.206]);head(a,'c','Recalibration with 27 pilot tests');tidy(a)
 z=csv('calibration_summary').query("site=='FMP_U2OS'").set_index('arm')
 for i,k in enumerate(['raw_brier','shift_brier','slope_brier']):
  for arm,off,c in [('B',.185,blue),('BM',-.185,teal)]:
   x=z.loc[arm,k];y=2-i+off;a.barh(y,x,color=c,height=.31);a.text(x+.006,y,f'{x:.4f}',va='center',fontsize=7.4)
 a.set_yticks([0,1,2],['Intercept and slope','Intercept only','Unadjusted']);a.set_xlim(0,.407);a.set_xticks([0,.1,.2,.3,.4]);a.set_xlabel('Mean Brier score in the remaining scaffolds')
 save(f,6)
def coverage():
 data=csv('lists')
 assert not data.duplicated(['source','model','key','assay']).any()
 records=[]
 for site in ['FMP_U2OS','Broad']:
  sets=[]
  for arm in ['B','BM']:
   a=data[(data.source==site)&(data.model==arm)]
   y=a[a.y==1]
   s=set(y.key)
   sets.append(s)
   row=dict(source=site,model=arm,tests=len(a),hits=len(y),distinct=len(s),repeat=len(y)-len(s))
   if site=='FMP_U2OS':
    cond=y.assay.str.startswith('RXR')
    x,z=set(y[cond].key),set(y[~cond].key)
    row.update(rxr_only=len(x-z),both=len(x&z),other_only=len(z-x))
    assert len(x|z)==len(s)
   records.append(row)
  for r in records[-2:]:r.update(common=len(sets[0]&sets[1]))
 pd.DataFrame(records).to_csv(out/'Figure_3_counts.csv',index=False)
 f=plt.figure(figsize=(6.5,5.48))
 dark='#203746'
 def panel(rect,tag,title,rows,cols,pal,ticks,unit,labels):
  ax=f.add_axes(rect)
  ax.set_xlim(0,ticks[-1]);ax.set_xticks(ticks)
  ax.set_ylim(-.57,1.57)
  ax.set_yticks([1,0],['Structure + count','+ morphology'])
  ax.tick_params(axis='y',length=0,pad=6)
  ax.set_axisbelow(True)
  for tick in ticks[:-1]:ax.axvline(tick,color='#DFE6E9',lw=.45,zorder=0)
  for side in ['left','bottom']:ax.spines[side].set_visible(False)
  for j,r in enumerate(rows):
   offset=0
   for key,color in zip(cols,pal):
    v=r[key]
    ax.barh(1-j,v,left=offset,height=.64,color=color,edgecolor='white',linewidth=.65)
    ax.text(offset+v/2,1-j,str(v),ha='center',va='center',fontsize=8.2,color='white' if color!=light else dark,fontweight='bold')
    offset+=v
   ax.text(offset+ticks[-1]*.021,1-j,str(offset),va='center',fontsize=8.5,color=dark,fontweight='bold')
  f.text(.017,rect[1]+rect[3]+.049,tag,fontsize=10.2,weight='bold')
  f.text(.062,rect[1]+rect[3]+.049,title,fontsize=9.0,weight='bold')
  f.text(.968,rect[1]+rect[3]+.049,unit,fontsize=8.2,ha='right',color='#425760')
  handles=[mpl.patches.Patch(fc=c,label=l) for l,c in zip(labels,pal)]
  ax.legend(handles=handles,ncol=len(cols),loc='lower left',bbox_to_anchor=(-.012,.99),handlelength=1.25,handleheight=.8,borderpad=0,handletextpad=.5,columnspacing=1.8,fontsize=8)
 light='#BFD9DA'
 for j,(tag,lab0,ticks) in enumerate([('a','Nuclear receptors, FMP-U2OS',np.arange(0,101,20)),('b','Broad',np.arange(0,551,100))]):
  pair=records[2*j:2*j+2]
  panel([.207,.773-j*.362,.745,.144],tag,lab0+f"  ({pair[0]['tests']:,} tests)",pair,['distinct','repeat'],[blue,light],ticks,'Active compound–assay pairs',['First hit per compound','Additional hits on the same compounds'])
  shared=pair[0]['common']
  values=[pair[0]['distinct']-shared,shared,pair[1]['distinct']-shared]
  f.text(.062,.695-j*.362,'Distinct actives',va='center',weight='bold',fontsize=8.2,color=dark)
  for pos,label,value in zip([.242,.487,.68],['Baseline only','Shared','Augmented list only'],values):
   f.text(pos,.695-j*.362,f'{label}  {value}',va='center',fontsize=8.2,color=dark)
 panel([.207,.054,.745,.144],'c','Overlap across receptor groups, FMP-U2OS',records[:2],['rxr_only','both','other_only'],[purple,teal,light],np.arange(0,31,5),'Distinct active compounds',['RXR only','Both groups','Other receptors only'])
 save(f,3)



if __name__=='__main__':
 one();two();coverage();five();six();seven();three()
