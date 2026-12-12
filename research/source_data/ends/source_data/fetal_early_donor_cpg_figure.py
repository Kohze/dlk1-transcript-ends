"""Comparison of genotype effects at exon-end CpGs of alternative splice donors."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
a=pd.read_table(root/"fetal_early_donor_cpg_usage.tsv.gz").query("min_depth>=3 and target_pooled>=5 and others_pooled>=5")
b=pd.read_table(root/"fetal_limb_donor_boundary_independent_panel.tsv").dropna(subset=["ringel_drop"])
meta=pd.read_table(root/"fetal_auclair_embryo_junctions.tsv").sort_values("sample_title")
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
fig,grid=plt.subplots(2,2,figsize=(8,6),layout="constrained")
axes=grid.ravel()
ax=axes[0]
ax.scatter(100*a.methyl_delta,100*a.usage_delta,s=12,alpha=.5,color="#758592")
f=a.query("chrom=='chr12' and pos==109459830").iloc[0]
ax.scatter(100*f.methyl_delta,100*f.usage_delta,s=34,color="#00786e",zorder=3)
ax.annotate("Dlk1",(100*f.methyl_delta,100*f.usage_delta),xytext=(5,-11),textcoords="offset points",color="#00786e")
ax.axvline(-20,ls=":",color=".45",lw=.8)
ax.axhline(0,ls=":",color=".45",lw=.8)
ax.set(xlabel="Boundary CpG change (pp)",ylabel="Donor-use change (pp)")
ax=axes[1]
for r in meta.itertuples():
    is_ko="3BKO" in r.sample_title
    n=f[r.sample_acc+"_total"]
    x=f[r.sample_acc+"_target"]
    ax.scatter(n,100*x/n,s=30,color="#ac5037" if is_ko else "#0a7775")
ax.set(xlim=(0,22),ylim=(-2,45),xlabel="Fragments reaching acceptor",ylabel="D share at Dlk1 acceptor 117 (%)")
ax.text(.95,.95,"WT",ha="right",va="top",color="#0a7775",transform=ax.transAxes)
ax.text(.95,.87,"KO",ha="right",va="top",color="#ac5037",transform=ax.transAxes)
ax=axes[2]
ax.scatter(100*b["drop"],100*b.ringel_drop,s=24,color="#758592")
f=b.query("chrom=='chr12'").iloc[0]
ax.scatter(100*f["drop"],100*f.ringel_drop,s=34,color="#00786e")
ax.annotate("Dlk1",(100*f["drop"],100*f.ringel_drop),xytext=(-23,-13),textcoords="offset points",color="#00786e")
ax.plot([0,60],[0,60],ls=":",color=".5",lw=.8)
ax.set(xlabel="Auclair RRBS loss (pp)",ylabel="Ringel WGBS loss (pp)")
ax=axes[3]
data=pd.read_table(root/"fetal_early_donor_cpg_detection.tsv.gz").query("wt_only")
ax.scatter(100*data.methyl_delta,100*data.wt_only_rarefied_probability,color="#758592",s=22)
f=data.query("chrom=='chr12' and pos==109459830").iloc[0]
ax.scatter(100*f.methyl_delta,100*f.wt_only_rarefied_probability,color="#00786e",s=34)
ax.annotate("Dlk1",(100*f.methyl_delta,100*f.wt_only_rarefied_probability),xytext=(5,4),textcoords="offset points",color="#00786e")
ax.set(xlabel="Boundary CpG change (pp)",ylabel="WT-only detection retained (%)")
for ax,title in zip(axes,["a   E8.5 whole embryo","b   E8.5 specimen counts","c   E11.5 limb cohorts","d   Depth sensitivity at E8.5"]):
    ax.set_title(title,loc="left",weight="bold",fontsize=10)
for ext in ["pdf","svg"]: fig.savefig(root/("fetal_early_donor_cpg_figure."+ext))
