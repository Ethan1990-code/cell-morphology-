from inputs import *
sys.path.insert(0,str(v))
from matched_null import draws
arms=['B','BM','BA','BAM']
def run():
 z=pd.read_csv(w/'r14_predictions.csv.gz').dropna(subset=['y']).rename(columns={'parent_key':'key'})
 sel=pd.read_csv(w/'r14_selected.csv.gz').rename(columns={'parent_key':'key'})
 sel=sel[sel.pool=='known_pct']
 out=[]
 for site,g in z.groupby('site'):
  for arm in arms:
   s=sel[(sel.site==site)&(sel.arm==arm)]
   for seed in [20261217,20261218]:
    # Retain the same tested pairs and the two sets of margins. Replay identical paths for binary and quantified outcomes.
    for kind in ['y','q_ok']:
     data=g.assign(y=g[kind].astype(float))
     b=s.assign(y=s[kind].astype(float))
     samples,k=draws(data,b,np.random.default_rng(seed))
     out.append(dict(site=site,arm=arm,seed=seed,measure=kind,observed=int(b.y.sum()),expected=samples[:,0].mean(),parents=b[b.y==1].key.nunique(),exp_parents=samples[:,1].mean(),swaps=k,draws=len(samples),sd=samples[:,0].std()))
  print(site,flush=True)
 x=pd.DataFrame(out);save(x,'r14_reassignment.csv')
 print(x.groupby(['site','measure','arm'])['expected'].mean().unstack().round(2))
if __name__=='__main__':run()
