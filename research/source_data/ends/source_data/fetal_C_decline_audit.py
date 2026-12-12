"""Compare the replicated midbrain C decline with every adjacent stage in the two prenatal brain series."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
x=pd.read_table(root/'fetal_donor_balance_specimens.tsv')
rows=[]
series=['ENCODE','GSE100685']
rng=np.random.default_rng(20261202)
n=20000
for tissue,g in x.groupby('tissue'):
    for day in sorted(g.age.unique())[:-1]:
        v=g[g.age.isin([day,day+1])].sort_values(['series','age','biosample'])
        assert len(v)==8
        target=int(v.C_donor_depth.min())
        counts=v.C.to_numpy()
        total=v.C_donor_depth.to_numpy()
        thinned=rng.hypergeometric(counts,total-counts,target,size=(n,8)).reshape(n,2,2,2)
        draws=100*thinned.mean(axis=3)/target
        change=draws[:,:,0]-draws[:,:,1]
        share=(100*counts/total).reshape(2,2,2)
        signal=share[:,0].mean(1)-share[:,1].mean(1)
        separation=share[:,0].min(1)-share[:,1].max(1)
        # Exact one-sided test per experiment, with specimen labels exchanged only within this interval.
        ps=[]
        for four,actual in zip(share.reshape(2,4),signal):
            null=[four[list(ii)].mean()-four[list(set(range(4))-set(ii))].mean() for ii in combinations(range(4),2)]
            ps.append(np.mean(np.array(null)>=actual-1e-10))
        rows.append(dict(tissue=tissue,start=day,depth=target,encode_loss=signal[0],external_loss=signal[1],
                         weaker_loss=signal.min(),minimum_specimen_loss=separation.min(),
                         encode_p=ps[0],external_p=ps[1],conjunction_p=max(ps),
                         thinned_decline_both=(change>0).all(axis=1).mean(),
                         thinned_separation_both=(thinned[:,:,0].min(2)>thinned[:,:,1].max(2)).all(1).mean()))
out=pd.DataFrame(rows)
out['rank']=out.weaker_loss.rank(method='min',ascending=False).astype(int)
out.sort_values('rank').to_csv(root/'fetal_C_decline_audit.tsv',sep='\t',index=False)
print(out.sort_values('rank').round(3).to_string(index=False))
