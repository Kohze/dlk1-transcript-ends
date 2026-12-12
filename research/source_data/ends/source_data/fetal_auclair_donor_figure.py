"""Show methylation at the exon-end CpG and the depth of the independent embryo RNA evidence."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
early=pd.read_table(root/"fetal_auclair_embryo_dmr.tsv").query("pos0==109459830")
late=pd.read_table(root/"fetal_limb_rna_domain_methylation.tsv").query("pos0==109459830")
edges=pd.read_table(root/"fetal_auclair_embryo_junctions.tsv").sort_values("sample_title")
expr=pd.read_table(root/"fetal_auclair_embryo_domain_rna.tsv").set_index("Gene_ID")
motifs=pd.read_table(root/"fetal_limb_rna_words.tsv")
assert any(s[:12].endswith("CG") for s in motifs.query("donor=='D' and overhang==12").sequence)
fig=plt.figure(figsize=(7.1,7.2),layout="constrained")
axes=fig.subplot_mosaic("ab;cd;ee")
a,b,c,d,e=axes.values()
colors={"WT":"#167579","3AKO":"#71559a","3BKO":"#aa502d"}
def dots(ax,x,vals,group):
    v=np.asarray(vals)
    ax.scatter(x+(np.arange(len(v))-(len(v)-1)/2)*.10,v,color=colors[group],s=22)
for j,g in enumerate(["WT","3AKO","3BKO"]):
    dots(a,j,100*early.loc[early.group==g,"protection"],g)
a.set(xticks=range(3),xticklabels=["WT","Dnmt3a mutant","Dnmt3b mutant"],ylabel="Protection (%)",title="(a) E8.5 embryo, D donor CpG")
for j,study in enumerate(["GSE60334","GSE185765"]):
    for ii,g in enumerate(["WT","KO"]):
        dots(b,j+(ii-.5)*.24,100*late.loc[(late.study==study)&(late.filename_genotype==g),"value"],"WT" if g=="WT" else "3BKO")
b.set(xticks=[0,1],xticklabels=["Auclair","Ringel"],ylabel="Protection (%)",title="(b) E11.5 forelimb, same CpG")
for ax in (a,b):ax.set_ylim(-3,61)
for j,gene in enumerate(["Dlk1","Meg3","Mirg"]):
    wt=expr.loc[gene,[f"NormCounts_WT{i}" for i in [1,2,3]]].to_numpy(dtype=float)
    ko=expr.loc[gene,[f"NormCounts_3BKO{i}" for i in [1,2,3]]].to_numpy(dtype=float)
    dots(c,j-.14,wt/wt.mean(),"WT")
    dots(c,j+.14,ko/wt.mean(),"3BKO")
c.axhline(1,lw=.7,ls=":",color=".45")
c.set(xticks=range(3),xticklabels=["Dlk1","Meg3","Mirg"],ylabel="RNA / wild-type mean",title="(c) E8.5 whole-embryo RNA")
for j,g in enumerate(["WT","3BKO"]):
    for row in edges[edges.sample_title.str.contains(g)].itertuples():
        d.scatter(row.C_all,row.D_all,s=25,color=colors[g])
d.set(xlabel="C-donor junction reads",ylabel="D-donor junction reads",title="(d) E8.5 junction coverage",ylim=(-.4,6),xlim=(0,40))
pairs=pd.read_table(root/"fetal_auclair_encode_donor_pairs.tsv").query("min_depth>=20 and delta_dna>0")
e.axhline(0,color=".5",ls=":",lw=.8)
e.scatter(pairs.delta_dna,pairs.delta_donor,s=16,color="#374f68",alpha=.85)
e.set(xlabel="Within-pair difference in CpG protection (percentage points)",
      ylabel="Difference in D use (pp)",title="(e) Matched ENCODE specimens from the same tissue and day")
for ax in axes.values():
    ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.title.set_fontsize(10)
for ext in ("pdf","svg"):fig.savefig(root/("fetal_auclair_donor_figure."+ext))
