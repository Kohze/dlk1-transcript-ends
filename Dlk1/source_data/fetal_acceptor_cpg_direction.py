"""Measure the direction of discordant CpG protection at the two Dlk1 acceptors."""
from pathlib import Path
import pandas as pd
from scipy.stats import binomtest

root=Path(__file__).resolve().parent
near,far=109460047,109460107
joint=pd.read_table(root/"fetal_pair_cpg_fragment_joint.tsv").set_index("specimen")
meta=pd.read_table(root/"fetal_pair_cpg_fragment_sources.tsv").set_index("biosample")
assert joint.index.is_unique and set(joint.index)==set(meta.index)
strand=pd.read_table(root/"fetal_pair_cpg_local_counts.tsv").query("a==@near and b==@far")
print(strand.groupby("strand")[["n10","n01"]].sum())
delta=joint["10"]-joint["01"]
print("fragment signs",delta.gt(0).sum(),delta.lt(0).sum(),delta.eq(0).sum())
print("fragment discordants",joint["10"].sum(),joint["01"].sum())
print("specimen sign p",binomtest(delta.gt(0).sum(),delta.ne(0).sum()).pvalue)
cpg=pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz")
cpg=cpg[cpg.reference_C.isin([near,far]) & (cpg.depth>=5)]
keys=["biosample","tissue","age"]
table=cpg.pivot(index=keys,columns="reference_C",values="methylation").dropna().reset_index()
table["near_minus_far_pp"]=table[near]-table[far]
table["fragment_panel"]=table.biosample.isin(meta.index)
table.to_csv(root/"fetal_acceptor_cpg_direction.tsv",sep="\t",index=False)
held=table[~table.fragment_panel]
summaries=[]
for tissue,g in held.groupby("tissue"):
    stage=g.groupby("age").near_minus_far_pp.mean()
    summaries.append(dict(tissue=tissue,specimens=len(g),stages=len(stage),
                          positive_specimens=g.near_minus_far_pp.gt(0).sum(),
                          positive_stages=stage.gt(0).sum(),mean_pp=stage.mean()))
out=pd.DataFrame(summaries)
out.to_csv(root/"fetal_acceptor_cpg_direction_tissues.tsv",sep="\t",index=False)
print(out.round(2).to_string(index=False))
print("held",len(held),held.near_minus_far_pp.gt(0).sum(),held.near_minus_far_pp.lt(0).sum(),
      "equal tissue/stage mean",out.mean_pp.mean())
