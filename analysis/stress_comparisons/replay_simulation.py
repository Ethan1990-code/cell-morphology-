from pathlib import Path
import sys, inspect
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
out=Path(__file__).resolve().parent
original=out.parent/'EUOS_locked_fusion_evaluation_2026-09-21_v2'
sys.path.insert(0,str(original))
import run_simulations as sim
# Replay exactly the archived routine, adding only three returned diagnostics.
source=inspect.getsource(sim.one)
assert source.count('return row')==1
namespace=dict(vars(sim))
exec(source.replace('return row',"row.update({f'lab_{i+1}': v for i,v in enumerate(g.mean(axis=1))}); return row"),namespace)
old=pd.read_csv(original/'simulation_formal_replicates.csv',keep_default_na=False)
with threadpool_limits(1):
 rows=[namespace['one'](x.scenario,x.n,x.noise,x.repetition,x.seed) for x in old.itertuples()]
new=pd.DataFrame(rows)
for col in ['simple_ci_accept','context_005_accept','seed']:
 assert new[col].equals(old[col]),col
assert np.allclose(new.target_gain,old.target_gain,atol=1e-6)
new['min_gain']=new[['lab_1','lab_2','lab_3']].min(axis=1)
new['near_margin']=(new.min_gain+.005).abs()<=.005
new['pass_but_below']=(new.simple_ci_accept==1)&(new.min_gain<-.005)
new.to_csv(out/'simulation_local_gains.csv',index=False)
print(new.groupby(['scenario','subtype']).agg(n=('seed','size'),near=('near_margin','sum'),blocked=('pass_but_below','sum')).to_string())

