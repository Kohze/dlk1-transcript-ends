"""Report sensitivity of forelimb donor and acceptor estimates to the two wild-type filename groups."""
from pathlib import Path
import numpy as np
import pandas as pd

MEASURES=["D_share","C_far_pct","D_far_pct","gap_pp","C_117_within_far_pct","D_117_within_far_pct"]

def comparisons(counts, sources):
    labels=sources.query("gene=='Dlk1'")[["gsm","url"]].copy()
    labels["g4_label"]=labels.url.str.split("/").str[-1].str.contains("wt-G4",regex=False)
    data=counts.merge(labels[["gsm","g4_label"]],on="gsm",validate="many_to_one")
    assert len(data)==len(counts)
    output=[]
    for (mate,k),g in data.groupby(["mate","overhang"]):
        wt=g[g.genotype=="wt"]
        ko=g[g.genotype=="deltaDNMT3B"]
        assert (len(ko),len(wt),sum(wt.g4_label))==(2,6,2)
        for label,control in [("all",wt),("G4 filename",wt[wt.g4_label]),("other filename",wt[~wt.g4_label])]:
            for measure in MEASURES:
                left=control[measure].dropna()
                right=ko[measure].dropna()
                delta=(right.to_numpy()[:,None]-left.to_numpy()).ravel()
                complete=len(left)==len(control) and len(right)==len(ko)
                output.append(dict(mate=mate,overhang=k,comparison=label,measure=measure,
                                   wt_observed=len(left),ko_observed=len(right),complete=complete,
                                   wt_mean=left.mean(),ko_mean=right.mean(),
                                   ko_minus_wt=right.mean()-left.mean() if complete else np.nan,
                                   min_pair_delta=delta.min() if complete else np.nan,
                                   max_pair_delta=delta.max() if complete else np.nan))
    return pd.DataFrame(output)

if __name__=="__main__":
    root=Path(__file__).resolve().parent
    counts=pd.read_table(root/"fetal_limb_rna_junction_counts.tsv")
    sources=pd.read_table(root/"fetal_limb_rna_coverage.tsv")
    comparisons(counts,sources).to_csv(root/"fetal_limb_rna_control_sensitivity.tsv",sep="\t",index=False)
