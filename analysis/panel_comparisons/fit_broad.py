from rebuild import *
from sklearn.model_selection import GroupKFold
from rdkit import Chem,rdBase
from rdkit.Chem import rdFingerprintGenerator
from sklearn.linear_model import LogisticRegression
from sklearn.decomposition import PCA
from scipy.sparse import csr_matrix
from sklearn.metrics import brier_score_loss,average_precision_score
import warnings
def main():
 u=pd.read_csv(w/'broad_units.csv')
 tasks=list(json.loads((v/'coverage.json').read_text())['0.9']['n_positives'])
 dat=np.load(w/'broad_features.npz')
 assert np.array_equal(u.key,dat['keys']) and u.key.is_unique and not u.seen_eu.any()
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 S=np.asarray([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in u.parent],dtype='float32')
 C=dat['C'].astype(float);M=dat['M'].astype(float)
 assert np.isfinite(C).all()
 scores=[];qc=[]
 for fold,(tr,te) in enumerate(GroupKFold(5).split(u,groups=u.scaffold)):
  assert not set(u.scaffold[tr])&set(u.scaffold[te])
  assert not set(u.key[tr].str[:14])&set(u.key[te].str[:14])
  keep=(np.isfinite(M[tr]).mean(axis=0)>=.8)&(np.nanstd(M[tr],axis=0)>1.e-10)
  m=M[:,keep]; m=np.where(np.isfinite(m),m,np.nanmedian(m[tr],axis=0)); center=m[tr].mean(0);sd=m[tr].std(0)
  def scale(z):return (z-z[tr].mean(0))/np.maximum(z[tr].std(0),1e-10)
  A=scale(np.sqrt(np.mean((m/sd)**2,axis=1))[:,None])
  pca=PCA(n_components=64,random_state=0,svd_solver='randomized').fit((m[tr]-center)/sd)
  pc=pca.transform((m-center)/sd)
  B=np.c_[S,scale(C)]
  pr={a:u.loc[te,['key','scaffold','brd']].assign(assay=a,site='CDRP',fold=fold,y=u.loc[te,a].astype(int)) for a in tasks}
  for arm,X in [('B',B),('BA',np.c_[B,A]),('BM',np.c_[B,pc]),('BAM',np.c_[B,A,pc])]:
   x=csr_matrix(X[tr]);vte=csr_matrix(X[te])
   for a in tasks:
    lr=LogisticRegression(C=1,solver='liblinear',random_state=0,max_iter=2000)
    lr.fit(x,u[a].to_numpy(int)[tr])
    assert lr.n_iter_.max()<lr.max_iter
    pr[a][arm]=lr.predict_proba(vte)[:,1]
    y=pr[a].y
    qc.append(dict(fold=fold,arm=arm,assay=a,features=int(keep.sum()),train_n=len(tr),test_n=len(te),niter=lr.n_iter_[0],test_pos=int(y.sum()),train_pos=int(u[a][tr].sum()),n_scaf=u.scaffold[te].nunique(),brier=brier_score_loss(y,pr[a][arm]),ap=average_precision_score(y,pr[a][arm]),mean_predicted=pr[a][arm].mean()))
  scores.extend(pr.values())
  print('fold',fold,len(te),flush=True)
 raw=pd.concat(scores,ignore_index=True)
 assert len(raw)==5*len(u) and not raw.duplicated(['key','assay']).any()
 raw.to_csv(w/'broad_predictions.csv.gz',index=False);pd.DataFrame(qc).to_csv(w/'broad_cv.csv',index=False)
if __name__=='__main__':
 with threadpool_limits(2): main()
