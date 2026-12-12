"""Separate length dependence of mixture fitting and molecule-abundance reporting."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import compatible,fit
from fetal_liver_cls_subsets import parse,base,extra
root=Path(__file__).resolve().parent
stem="fetal_liver_cls_length_steps"
C=["anchTM_000000343634","anchTM_000000343650"]
C2="anchTM_000000343639"
models=extra.set_index("model")
lengths=[sum(b-a for a,b in parse(models.loc[m,"exons"]))-99 for m in C]
ref=pd.read_table(root/"fetal_liver_cls_benchmark_end_model_test.tsv").query("model=='M39'")
folds=[]
support=[]
for lib in ref.itertuples():
    data=pd.read_table(root/(lib.bam+"_fragments.tsv.gz"))
    data["fold"]=[int(v[:8],16)%5 for v in data.fragment]
    x=data.groupby(["blocks","fold"]).size().unstack(fill_value=0)
    blocks=[parse(s) for s in x.index]
    diag=[any((u[1],v[0]) in ((109459892,109460111),(109459892,109460117)) and min(u[1]-u[0],v[1]-v[0])>=8 for u,v in zip(b,b[1:])) for b in blocks]
    n=x.loc[diag].sum().to_numpy()
    cols=np.array([[compatible(b,parse(models.loc[m,"exons"])) for m in [*C,C2]] for b in blocks])
    counts=x.sum(axis=1).to_numpy()
    assert not (cols[:,1]&~cols[:,0]).any()
    support.append([lib.bam,lib.tissue,*[counts[ix].sum() for ix in [cols[:,0],cols[:,1],cols[:,0]!=cols[:,1],cols[:,1]&cols[:,2]]]])
    for model in C:
        tx=pd.concat([base,models.loc[[model,C2]]])
        exons=[parse(v) for v in tx.exons]
        classes,inv=np.unique([[compatible(b,e) for e in exons] for b in blocks],axis=0,return_inverse=True)
        for fold in range(5):
            train=np.bincount(inv,weights=counts-x[fold])
            for fitlen in lengths:
                eff=np.array([sum(b-a for a,b in e)-99 for e in exons])
                eff[-2]=fitlen
                w=fit(classes,train,eff)*eff
                for outlen in lengths:
                    out_eff=eff.copy()
                    out_eff[-2]=outlen
                    mol=w/out_eff
                    pct=100*mol[tx.route.eq('C2')].sum()/mol[tx.route.isin(['C','C2'])].sum()
                    folds.append([lib.bam,lib.tissue,model,fold,n[fold],fitlen,outlen,pct])
f=pd.DataFrame(folds,columns=["bam","tissue","C_model","fold","diagnostic","fit_length","output_length","predicted"])
f.to_csv(root/(stem+"_folds.tsv"),sep="\t",index=False)
keys=["bam","tissue","C_model","fit_length","output_length"]
p=f.assign(weighted=f.predicted*f.diagnostic).groupby(keys,as_index=False)[["weighted","diagnostic"]].sum()
p["predicted"]=p.weighted/p.diagnostic
p=p.drop(columns="weighted").merge(ref[["bam","observed"]],validate="many_to_one")
p["absolute_error"]=abs(p.predicted-p.observed)
p.to_csv(root/(stem+".tsv"),sep="\t",index=False)
sup=pd.DataFrame(support,columns=["bam","tissue","compatible_C634","compatible_C650","distinguish_starts","compatible_C650_and_C2639"])
sup.to_csv(root/(stem+"_start_support.tsv"),sep="\t",index=False)
print("Lengths:",lengths,"Maximum possible final-only percentage-point change:",100*np.tanh(abs(np.log(lengths[0]/lengths[1]))/4))
print(p.groupby(["C_model","fit_length","output_length"]).predicted.mean())
print(sup.to_string(index=False))
