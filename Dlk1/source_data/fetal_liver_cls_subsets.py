"""Exhaust all subsets of the six published Dlk1 C/C2 liver models with fixed read folds."""
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit
from fetal_end_models import compatible

root=Path(__file__).resolve().parent
stem="fetal_liver_cls_subsets"
def parse(s):
    return tuple(tuple(map(int,z.split("-"))) for z in s.split(","))
@njit(nogil=True)
def score(classes,counts,eff,is_c,is_c2):
    # Same EM normalization, initial weights and stopping rules as fetal_end_models.fit.
    k=len(eff)
    weights=np.full(k,1/k)
    n=counts/counts.sum()
    nxt=np.zeros(k)
    for it in range(50000):
        nxt[:]=0
        for i in range(len(n)):
            if n[i]==0:continue
            den=0.
            for j in range(k):
                if classes[i,j]:den+=weights[j]/eff[j]
            if den<=0:continue
            contribution=n[i]/den
            for j in range(k):
                if classes[i,j]:nxt[j]+=contribution/eff[j]
        change=0.
        for j in range(k):
            nxt[j]*=weights[j]
            change=max(change,abs(nxt[j]-weights[j]))
            weights[j]=nxt[j]
        if change<1e-10:break
    assert change<1e-6
    w=nxt/eff
    return w[is_c2].sum()/(w[is_c].sum()+w[is_c2].sum())

def evaluate(item):
    bam,tissue=item
    d=pd.read_table(root/(bam+"_fragments.tsv.gz"))
    d["fold"]=[int(v[:8],16)%5 for v in d.fragment]
    x=d.groupby(["blocks","fold"]).size().unstack(fill_value=0).reindex(columns=range(5),fill_value=0)
    blocks=[parse(s) for s in x.index]
    mat=np.array([[compatible(b,e) for e in exons] for b in blocks])
    y=x.to_numpy()
    routes=[]
    for b in blocks:
        gaps={(a[1],v[0]) for a,v in zip(b,b[1:]) if min(a[1]-a[0],v[1]-v[0])>=8}
        routes.append(2 if (109459892,109460117) in gaps else 1 if (109459892,109460111) in gaps else 0)
    c2=y[np.array(routes)==2].sum(axis=0)
    total=c2+y[np.array(routes)==1].sum(axis=0)
    result=[]
    scenarios=[(sel,None) for size in range(7) for sel in combinations(range(6),size)]
    c_short=extra.index[extra.model.eq("anchTM_000000343650")].item()
    c_long=extra.index[extra.model.eq("anchTM_000000343634")].item()
    c2_long=extra.index[extra.model.eq("anchTM_000000343639")].item()
    scenarios.extend([((c_long,c2_long),c_short),((c_short,c2_long),c_long)])
    for sel,alternative in scenarios:
        ix=np.r_[np.arange(len(base)),[len(base)+v for v in sel]].astype(int)
        classes,inverse=np.unique(mat[:,ix],axis=0,return_inverse=True)
        freq=np.zeros((len(classes),5))
        np.add.at(freq,inverse,y)
        keep=classes.any(axis=1)
        freq=freq[keep]
        cl=np.ascontiguousarray(classes[keep])
        tr=freq.sum(axis=1)
        local_eff=eff[ix].copy()
        label=",".join(extra.model.iloc[list(sel)]) or "native"
        if alternative is not None:
            local_eff[len(base)]=eff[len(base)+alternative]
            label+=";C_length_from_"+extra.model.iloc[alternative]
        pred=np.array([score(cl,tr-freq[:,i],local_eff,labels[ix]=="C",labels[ix]=="C2") for i in range(5)])
        pct=100*np.average(pred,weights=total)
        observed=100*c2.sum()/total.sum()
        result.append((bam,tissue,label,len(sel),sum(extra.route.iloc[list(sel)]=="C"),sum(extra.route.iloc[list(sel)]=="C2"),int(tr.sum()),int(total.sum()),observed,pct,abs(pct-observed),np.sum(c2*(1-pred)**2+(total-c2)*pred**2)/total.sum()))
    print(bam,"complete",flush=True)
    return result

base=pd.read_table(root/"fetal_postnatal_M39_models.tsv")
extra=pd.read_table(root/"fetal_liver_cls_local_models.tsv").query("route in ('C','C2')").reset_index(drop=True)
assert len(extra)==6
all_models=pd.concat([base,extra])
exons=[parse(s) for s in all_models.exons]
eff=np.array([sum(b-a for a,b in e)-99 for e in exons],float)
labels=all_models.route.to_numpy(str)
if __name__=="__main__":
    ref=pd.read_table(root/"fetal_liver_cls_benchmark_end_model_test.tsv")
    jobs=list(ref[["bam","tissue"]].drop_duplicates().itertuples(index=False,name=None))
    with ThreadPoolExecutor(4) as pool:
        rows=[r for rr in pool.map(evaluate,jobs) for r in rr]
    out=pd.DataFrame(rows,columns=["bam","tissue","subset","n_models_added","C_models","C2_models","compatible","informative","observed","predicted","absolute_error","brier"])
    counter=out.subset.str.contains(";")
    out[counter].to_csv(root/(stem+"_length_controls.tsv"),sep="\t",index=False)
    out=out[~counter]
    for n,label in [(0,"M39"),(6,"CLS C and C2")]:
        g=out[out.n_models_added.eq(n)].merge(ref[ref.model.eq(label)],on="bam",suffixes=("","_ref"),validate="one_to_one")
        assert np.allclose(g.predicted,g.predicted_ref,atol=1e-6) and (g.compatible==g.compatible_ref).all()
    out.to_csv(root/(stem+".tsv"),sep="\t",index=False)
    print(out.groupby(["C_models","C2_models"]).absolute_error.agg(["min","mean","max"]).round(2))

