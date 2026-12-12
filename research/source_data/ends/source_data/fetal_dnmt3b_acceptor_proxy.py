"""Audit E11.5 perturbation coverage and check neighboring CpGs as developmental proxies."""
from pathlib import Path
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parent
rrbs_name="dlk1_dnmt3b_rrbs.tsv"
rr=pd.read_table(next(f for f in (root/rrbs_name,root.parent/rrbs_name,root/"fetal_dnmt3b_rrbs_source.tsv") if f.exists()))
rr.to_csv(root/"fetal_dnmt3b_rrbs_source.tsv",sep="\t",index=False)
focal=[109460047,109460107]
shared=rr.pivot(index="reference_C",columns="gsm",values="pct")
complete=shared.dropna(axis=1,how="all").dropna().index
# The closest three replicate-complete sites upstream of the near acceptor CpG.
proxy=sorted(s for s in complete if s<min(focal))[-3:]
assert proxy==[109459987,109460006,109460017]
assert rr[rr.reference_C.isin(focal)].pct.isna().all()
print(rr[rr.reference_C.isin(proxy)].groupby(["condition","rep"]).pct.agg(["count","mean"]))
cpg=pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz").query("depth>=5")
wide=cpg.pivot(index=["biosample","tissue","age"],columns="reference_C",values="methylation")
x=wide[proxy+focal].dropna().copy()
x["proxy"]=x[proxy].mean(axis=1)
x.reset_index().to_csv(root/"fetal_dnmt3b_proxy_specimens.tsv",sep="\t",index=False)
changes=[]
for (tissue,age),g in x.reset_index().groupby(["tissue","age"]):
    if len(g)!=2: continue
    g=g.sort_values("biosample")
    changes.append(dict(tissue=tissue,age=age,**{str(k):g[k].iloc[1]-g[k].iloc[0] for k in ["proxy",*focal]}))
d=pd.DataFrame(changes)
d.to_csv(root/"fetal_dnmt3b_proxy_contrasts.tsv",sep="\t",index=False)
for site in focal:
    delta=d[str(site)]*d.proxy
    print(site,len(x),len(d),sum(delta>0),sum(delta<0),sum(delta==0),
          "median |proxy minus site|",np.median(abs(x.proxy-x[site])),
          "paired Spearman",d.proxy.corr(d[str(site)],method="spearman"))
