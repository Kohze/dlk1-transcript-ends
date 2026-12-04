"""Read-depth and alternative-donor controls for the E8.5 Dlk1 comparison."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
s=pd.read_table(root/"fetal_embryo_donor_depth_specimens.tsv")
r=pd.read_table(root/"fetal_embryo_donor_depth_rarefaction.tsv")
g=pd.read_table(root/"fetal_embryo_donor_spacing_controls.tsv.gz")
f=g.query("chrom=='chr12' and first==109459833 and second==109459893").iloc[0]
g=g[(g.chrom!="chr12")&g.pooled_pct.between(f.pooled_pct/2,2*f.pooled_pct)&g.pooled_depth.between(f.pooled_depth/2,2*f.pooled_depth)&g.ko_depth.between(f.ko_depth/2,2*f.ko_depth)]
fig,(a,b,c)=plt.subplots(1,3,figsize=(7.1,2.95),layout="constrained")
colors={"WT":"#177578","KO":"#aa522e","KI":"#72558c"}
for j,(stage,h) in enumerate(s.groupby("stage",sort=False)):
    for i,grp in enumerate(["WT","KO","KI"]):
        v=h.loc[h.group==grp,"D_pct"]
        if len(v):a.scatter(j+(i-1)*.25+(np.arange(len(v))-1)*.045,v,color=colors[grp],s=16,label=grp if (j==0 or grp=="KI") else None)
a.set(xticks=[0,1],xticklabels=["E8.5","E11.5"],ylabel="D-donor use (%)",title="(a) Whole embryos")
a.legend(frameon=False,fontsize=7)
for i,row in r.iterrows():
    b.plot([0,1],[100*row.p_zero_subsample,100*row.p_zero_jeffreys],color="#738992",lw=.8,marker="o",ms=3)
b.set(xticks=[0,1],xticklabels=["Subsample","Predictive"],ylabel="Probability of three zeros (%)",title="(b) At mutant read depths",yscale="log",xlim=(-.2,1.2))
v=np.sort(g.delta)
c.step(v,np.arange(1,len(v)+1)/len(v),where="post",color="#324f60")
c.axvline(f.delta,ls="--",color=colors["KO"],lw=1)
c.set(xlabel="Mutant minus WT (pp)",ylabel="Cumulative fraction",title="(c) 72 donor pairs")
for ax in (a,b,c):
    ax.spines[["top","right"]].set_visible(False)
    ax.title.set_fontsize(9)
    ax.tick_params(labelsize=8)
    ax.xaxis.label.set_size(8)
    ax.yaxis.label.set_size(8)
for ext in ("pdf","svg"):fig.savefig(root/("fetal_embryo_donor_depth_figure."+ext))
