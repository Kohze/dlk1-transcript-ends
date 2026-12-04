"""Compute exact sampling probabilities for genotype-specific donor detection at equal per-embryo depth."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
root=Path(__file__).resolve().parent
a=pd.read_table(root/"fetal_early_donor_cpg_usage.tsv.gz").query("min_depth>=3 and target_pooled>=5 and others_pooled>=5").copy()
meta=pd.read_table(root/"fetal_auclair_embryo_junctions.tsv").sort_values("sample_acc")
ids=meta.sample_acc.to_list()
wt=meta.sample_title.str.contains("WT").to_numpy()
counts=a[[i+"_target" for i in ids]].to_numpy()
totals=a[[i+"_total" for i in ids]].to_numpy()
depth=totals.min(axis=1)
assert np.all(depth==a.min_depth)
p0=hypergeom.pmf(0,totals,counts,depth[:,None])
for name,mask in [("wt_only",wt),("ko_only",~wt)]:
    a[name]=(counts[:,mask].min(axis=1)>0)&(counts[:,~mask].max(axis=1)==0)
    a[name+"_rarefied_probability"]=(1-p0[:,mask]).prod(axis=1)*p0[:,~mask].prod(axis=1)
a=a[["chrom","strand","pos","acceptor","methyl_delta","usage_delta","min_depth","wt_only","ko_only","wt_only_rarefied_probability","ko_only_rarefied_probability"]]
a.to_csv(root/"fetal_early_donor_cpg_detection.tsv.gz",sep="\t",index=False)
print(a.iloc[:,-4:].sum())
print(a.query("chrom=='chr12' and pos==109459830").to_string(index=False))
print(a[a.wt_only].sort_values("methyl_delta").head(3).to_string(index=False))
