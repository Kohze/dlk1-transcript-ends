"""Check the direction and joint occurrence of protection in held-out ENCODE DNA."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom,binomtest

root=Path(__file__).resolve().parent
counts=pd.read_table(root/"fetal_acceptor_cpg_holdout_counts.tsv")
metadata=pd.read_table(root/"fetal_acceptor_cpg_direction.tsv").query("not fragment_panel")
original=pd.read_table(root/"fetal_pair_cpg_fragment_sources.tsv")
assert set(counts.biosample)==set(metadata.biosample) and not set(counts.biosample)&set(original.biosample)
joined=counts.merge(metadata[["biosample","tissue","age"]],on="biosample",validate="many_to_one")
def report(g):
    s=g.groupby("biosample")[["n00","n01","n10","n11"]].sum()
    delta=s.n10-s.n01
    null=np.array([1.])
    for r in g.itertuples():
        n=r.n00+r.n01+r.n10+r.n11
        if n==0:continue
        k=r.n10+r.n11
        draws=r.n01+r.n11
        null=np.convolve(null,hypergeom.pmf(np.arange(min(k,draws)+1),n,k,draws))
    assert np.isclose(null.sum(),1)
    positives=int(delta.gt(0).sum())
    decisive=int(delta.ne(0).sum())
    obs=s.n11.sum()
    return dict(specimens=len(s),spanning=int(s.sum().sum()),near_only=s.n10.sum(),far_only=s.n01.sum(),
                positive=positives,negative=decisive-positives,tied=len(s)-decisive,
                sign_p=binomtest(positives,decisive).pvalue if decisive else 1.,
                double=obs,expected=null@np.arange(len(null)),co_p=min(1.,2*min(null[:obs+1].sum(),null[obs:].sum())))
rows=[dict(tissue="All",**report(joined))]
for tissue,g in joined.groupby("tissue"):
    rows.append(dict(tissue=tissue,**report(g)))
out=pd.DataFrame(rows)
out.to_csv(root/"fetal_acceptor_cpg_holdout_summary.tsv",sep="\t",index=False)
print(out.round(5).to_string(index=False))
