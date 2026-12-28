"""Reproduce Figure S2 from paired contrasts. Usage: draw_s2.py OUTPUT INPUT_DIR."""
from pathlib import Path
import sys, re
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else root
out.mkdir(parents=True,exist_ok=True)
mpl.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':'#758891','pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'xtick.major.size':2.5,'ytick.major.size':2.5,'text.color':'#1D303B','axes.labelcolor':'#1D303B'})
a=pd.read_csv(root/'Figure_S2_a.csv')
b=pd.read_csv(root/'Figure_S2_b.csv').sort_values('SCM_minus_SC_logit_median',ascending=False)
fig=plt.figure(figsize=(6.5,5.55))
ax=fig.add_axes([.141,.167,.294,.748])
ax.axvline(0,ymin=.083,ls='--',color='#85939A',lw=.7)
labs=['SR-ARE','SR-MMP','SR-p53','NR-ER-LBD']
for i,name in enumerate(labs):
 z=a[a.assay==name].increment.values
 assert len(z)==15
 dy=np.arange(-7,8)*.015
 ax.scatter(z,i+dy,s=11,c='#798993',alpha=.68,lw=0)
 ax.plot(z.mean(),i,'D',ms=4,color='#B75420')
 ax.plot(np.median(z),i,'|',ms=10,mew=1.3,color='#235F91')
ax.set_yticks(range(4),labs)
ax.set_ylim(3.44,-.44)
ax.set_xlim(-.42,.114)
ax.set_xticks([-.4,-.3,-.2,-.1,0,.1])
ax.set_xlabel('AP difference vs structure\\n+ count proxy'.replace('\\n','\n'))
ax.set_title('a    JUMP fold differences',loc='left',pad=10,weight='bold',fontsize=9)
ax.legend(handles=[Line2D([],[],marker=m,color=c,ms=ms,ls='none',label=l) for m,c,ms,l in [('D','#B75420',4,'Mean'),('|','#235F91',9,'Median')]],loc='lower center',ncol=2,columnspacing=.6,handletextpad=.3,fontsize=7.4)
ax=fig.add_axes([.648,.167,.225,.748])
mat=b[['CM_minus_C_logit_median','SCM_minus_SC_logit_median']].values
lim=np.abs(mat).max()
im=ax.imshow(mat,cmap='PuOr_r',vmin=-lim,vmax=lim,aspect='auto')
def label(s):
 return re.sub(r'(RAR|RXR|PPAR|ROR|ER)([abg])_',lambda m:m[1]+dict(a='α',b='β',g='γ')[m[2]]+'_',s).replace('_Antagonist',' ant.').replace('_Agonist',' ago.')
ax.set_yticks(range(len(b)),[label(x) for x in b.assay],fontsize=7)
ax.set_xticks([0,1],['Count','Structure\n+ count'])
ax.set_xlabel('Comparator')
ax.set_title('b    EvE Bio baseline dependence',loc='center',pad=10,weight='bold',fontsize=8.8)
for i,j in np.ndindex(mat.shape):
 x=mat[i,j]
 ax.text(j,i,'0.00' if abs(x)<.005 else f'{x:+.2f}',ha='center',va='center',fontsize=7,color='white' if abs(x)>.65*lim else '#17232E')
cb=fig.colorbar(im,cax=fig.add_axes([.895,.33,.014,.414]))
cb.set_label('Median AP difference',fontsize=7.4);cb.ax.tick_params(labelsize=7)
fig.savefig(out/'Figure_S2.svg',facecolor='white',dpi=600)
fig.savefig(out/'Figure_S2.pdf',facecolor='white',dpi=600)
fig.savefig(out/'Figure_S2.tiff',facecolor='white',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
path=out/'Figure_S2.svg'
path.write_bytes(re.sub(br'<!DOCTYPE svg PUBLIC[^>]+>',b'',path.read_bytes()))
plt.close(fig)
