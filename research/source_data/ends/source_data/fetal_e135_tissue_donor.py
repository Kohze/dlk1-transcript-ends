"""Resolve a tissue contrast into C-pair selection and conditional C2 choice."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
raw=pd.read_table(root/"fetal_e135_tissue_donor_reads.tsv")
d=raw.pivot_table(index=["study","tissue","specimen"],columns="acceptor",values="reads",aggfunc="sum").fillna(0)
total=d.sum(axis=1)
assert (total>0).all()
s=pd.DataFrame({"n":total,"C":d[109460111],"C2":d[109460117],"B":d[109460045],"B150":d[109460042]})
s["other"]=s.n-s[["C","C2","B","B150"]].sum(axis=1)
s["pair"]=(s.C+s.C2)/s.n
s["within"]=s.C2/(s.C+s.C2)
for route in ["C","C2","B","B150","other"]:
    s[route+"_share"]=s[route]/s.n
s=s.reset_index()
s.to_csv(root/"fetal_e135_tissue_donor_specimens.tsv",sep="\t",index=False)
rows=[]
for study,g in s.groupby("study"):
    lib=g[g.tissue.eq("liver")]
    fb=g[g.tissue.eq("forebrain")]
    for l,f in product(lib.itertuples(),fb.itertuples()):
        w=100*(l.within-f.within)*(l.pair+f.pair)/2
        p=100*(l.pair-f.pair)*(l.within+f.within)/2
        delta=100*(l.C2_share-f.C2_share)
        np.testing.assert_allclose(w+p,delta,atol=1e-10)
        rows.append(dict(study=study,liver=l.specimen,forebrain=f.specimen,within_component=w,pair_component=p,
                         **{key:100*(getattr(l,key)-getattr(f,key)) for key in ["pair","within","C_share","C2_share","B_share","B150_share","other_share"]}))
result=pd.DataFrame(rows)
result.to_csv(root/"fetal_e135_tissue_donor_contrasts.tsv",sep="\t",index=False)
print(result.groupby("study").mean(numeric_only=True).round(2).to_string())
print(result.groupby("study").C2_share.agg(["min","max"]))
