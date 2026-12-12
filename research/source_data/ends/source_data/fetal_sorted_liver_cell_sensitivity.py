"""Conditional detection probability when each cell inherits its age-matched population odds."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import nchypergeom_fisher

root = Path(__file__).resolve().parent
raw = pd.read_table(root/"fetal_sorted_liver_counts.tsv")
bulk = raw[raw.platform=="GPL13112"].copy()
bulk["replicate"] = bulk.title.str.extract(r"#([12])$").astype(int)
cells = raw[raw.sorting=="P1 gate, DLK+"].copy()
cells = cells[(cells.C+cells.C2>0)&(cells.D+cells.D2>0)&(cells.C+cells.D>0)&(cells.C2+cells.D2>0)]
assert len(cells)==48 and cells.geo_accession.is_unique
assert bulk.groupby("age").replicate.nunique().eq(2).all()
def conditional_distribution(odds):
    total = np.array([1.])
    for _,cell in cells.iterrows():
        upstream = cell.C+cell.D
        reads = upstream+cell.C2+cell.D2
        donor_d = cell.D+cell.D2
        support = np.arange(min(upstream,donor_d)+1)
        # X counts the upstream acceptor among D-donor reads, the reciprocal odds convention.
        pmf = nchypergeom_fisher.pmf(support,reads,upstream,donor_d,1/odds[cell["embryonic day"]])
        total = np.convolve(total,pmf)
    assert np.isclose(total.sum(),1)
    return total

observed = cells.D.sum()
null = conditional_distribution(dict.fromkeys(bulk.age,1.))
critical = 2*np.minimum(np.cumsum(null),np.cumsum(null[::-1])[::-1]) <= .05
distributions={"D_reads":np.arange(len(null))}
summaries=[]
for label,rows in [("null",bulk),("pooled by age",bulk),("replicate 1",bulk[bulk.replicate==1]),("replicate 2",bulk[bulk.replicate==2])]:
    sums=rows.groupby("age")[["C","C2","D","D2"]].sum()
    odds=sums.D2*sums.C/(sums.D*sums.C2)
    assert np.isfinite(odds).all() and (odds>0).all()
    pmf=null if label=="null" else conditional_distribution(odds)
    distributions[label]=pmf
    tails=2*min(pmf[:observed+1].sum(),pmf[observed:].sum())
    summaries.append([label,observed,np.arange(len(pmf))@pmf,pmf[critical].sum(),min(1,tails),*np.searchsorted(pmf.cumsum(),[.025,.975])])
out=pd.DataFrame(summaries,columns=["scenario","observed_D","expected_D","reject_null_probability","two_sided_tail_at_observed","prediction_low","prediction_high"])
out.to_csv(root/"fetal_sorted_liver_cell_sensitivity.tsv",sep="\t",index=False)
pd.DataFrame(distributions).to_csv(root/"fetal_sorted_liver_cell_distributions.tsv",sep="	",index=False)
print(out.to_string(index=False))
