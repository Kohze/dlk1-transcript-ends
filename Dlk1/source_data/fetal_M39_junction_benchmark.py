"""Score held-out junction reads with training junctions, the other replicate and M39 end models."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import main
from fetal_postnatal_M39 import native

root = Path(__file__).resolve().parent
base = native()
c2, = [e for route,e in base if route=='C2']
models = base + [('C2', (*c2[:-1], (c2[-1][0], end))) for end in [109460381,109460622]]
main({'both': models}, 'fetal_M39_joint_benchmark')
joint = pd.read_table(root/'fetal_M39_joint_benchmark_end_model_folds.tsv')
old = pd.read_table(root/'fetal_postnatal_M39_end_model_folds.tsv')
meta = pd.read_table(root/'fetal_M39_joint_scores.tsv').query("model=='both ends'")[['bam','tissue','age']]
counts = joint.merge(meta,validate='many_to_one')
counts['n'] = counts.test_C + counts.test_C2
per_lib = counts.groupby(['bam','tissue','age'],as_index=False)[['test_C2','n']].sum()
records = []
for r in counts.itertuples():
    lib = per_lib[per_lib.bam.eq(r.bam)].iloc[0]
    peer, = per_lib[per_lib.tissue.eq(r.tissue) & per_lib.age.eq(r.age) & per_lib.bam.ne(r.bam)].itertuples()
    nc,nt = lib.test_C2-r.test_C2, lib.n-r.n
    preds = {'Joint ends':r.predicted,'Training junctions':(nc+.5)/(nt+1),
             'Other replicate':(peer.test_C2+.5)/(peer.n+1),'Training unsmoothed':nc/nt}
    for model in ['M39_native','M39_C2_109460381','M39_C2_109460622']:
        v=old[old.bam.eq(r.bam) & old.fold.eq(r.fold) & old.model.eq(model)].iloc[0]
        assert (v.test_C,v.test_C2)==(r.test_C,r.test_C2)
        preds[model]=v.predicted
    for model,p in preds.items():
        assert 0<=p<=1
        brier=(r.test_C2*(1-p)**2+r.test_C*p*p)
        if p in [0,1]:
            loss=0 if (p==1 and r.test_C==0) or (p==0 and r.test_C2==0) else np.inf
        else:
            loss=-(r.test_C2*np.log(p)+r.test_C*np.log1p(-p))
        records.append(dict(bam=r.bam,tissue=r.tissue,age=r.age,fold=r.fold,model=model,
                            n=r.n,test_C=r.test_C,test_C2=r.test_C2,predicted=p,
                            train_C2=nc,train_n=nt,peer_n=peer.n,peer_C2=peer.test_C2,
                            brier_sum=brier,logloss_sum=loss))
d=pd.DataFrame(records)
d.to_csv(root/'fetal_M39_junction_benchmark_folds.tsv',sep='\t',index=False)
g=d.groupby(['bam','tissue','age','model'])[['n','brier_sum','logloss_sum']].sum()
g['brier']=g.brier_sum/g.n
g['logloss']=g.logloss_sum/g.n
g.reset_index().to_csv(root/'fetal_M39_junction_benchmark_scores.tsv',sep='\t',index=False)
print(g.groupby('model')[['brier','logloss']].agg(lambda v: np.mean(v.to_numpy())))
print(g.logloss.unstack().round(4).to_string())
