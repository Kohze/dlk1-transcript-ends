"""Display accession-level E11.5 forelimb methylation and RNA controls."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
profiles=pd.read_table(root/"fetal_limb_dnmt3b_reprocessed.tsv")
profiles=profiles[profiles.pos0.isin([109460047,109460107])]
promoter=pd.read_table(root/"fetal_limb_dnmt3b_Zfp42_control.tsv").set_index("pos0").mean()
coverage=pd.read_table(root/"fetal_limb_rna_coverage.tsv").pivot(index=["genotype","rep"],columns="gene",values="mean_exonic")
fig,grid=plt.subplots(2,3,figsize=(7.1,5.55),layout="constrained")
axes=grid.flatten()
colors=["#147779","#a24e2d"]
for x,(name,g) in enumerate(profiles.groupby(profiles.url.str.contains("3BKO"),sort=False)):
    # Stable positions by filename genotype, regardless of record ordering.
    j=int(name)
    for i,(gsm,sub) in enumerate(g.groupby("gsm")):
        offset=(i-.5)*.11
        for k,pos in enumerate([109460047,109460107]):
            r=sub[sub.pos0==pos].iloc[0]
            xpos=k+.24*(j-.5)+offset
            axes[0].plot([xpos,xpos],[100*r.value,100*r.methbase],color=colors[j],lw=.8)
            axes[0].scatter(xpos,100*r.value,s=18,color=colors[j],zorder=3)
            axes[0].scatter(xpos,100*r.methbase,s=22,facecolors="white",edgecolors=colors[j],zorder=3)
        axes[1].scatter(j+offset,100*promoter[gsm],s=22,color=colors[j])
axes[0].set(xticks=[0,1],xticklabels=["Near","Far"],xlim=(-.35,1.35),ylim=(0,75),ylabel="Protection (%)",title="(a) Dlk1 acceptor CpGs")
axes[1].set(xticks=[0,1],xticklabels=["WT","KO"],xlim=(-.4,1.4),ylim=(0,75),ylabel="Mean protection (%)",title="(b) Zfp42 promoter")
for k,marker in enumerate(["Dlk1","Zfp42"]):
    for j,genotype in enumerate(["wt","deltaDNMT3B"]):
        y=coverage.loc[genotype,marker]/coverage.loc["wt",marker].mean()
        center=k+.25*(j-.5)
        axes[2].scatter(center+np.linspace(-.045,.045,len(y)),y,s=17,color=colors[j])
        axes[2].hlines(y.mean(),center-.09,center+.09,colors=colors[j],lw=1)
axes[2].axhline(1,lw=.7,ls=":",color=".45")
axes[2].set(xticks=[0,1],xticklabels=["Dlk1","Zfp42"],xlim=(-.35,1.35),yscale="log",ylabel="Exon coverage / WT mean",title="(c) Limb RNA")
axes[2].set_yticks([.25,.5,1,2,4,8],labels=["0.25","0.5","1","2","4","8"])
other=pd.read_table(root/"fetal_limb_other_perturbations.tsv")
cds=other[other.gene=="Dlk1 common CDS"]
groups=["WT-G4","WT-other","deltaDNMT3B","deltaD1","deltaD2","deltaD1-D2","deltaRex1"]
for j,group in enumerate(groups):
    v=cds.loc[cds.group==group,"coverage"]
    axes[3].scatter(v,np.full(len(v),j)+np.linspace(-.12,.12,len(v)),s=15,
                    color=colors[1] if group=="deltaDNMT3B" else colors[0] if group.startswith("WT") else "#72818c")
axes[3].set(yticks=range(7),yticklabels=["WT G4","WT other","Dnmt3b KO","\u0394D1","\u0394D2","\u0394D1+D2","\u0394Rex1"],ylim=(6.6,-.6),xlabel="Shared CDS coverage",title="(d) Dlk1 in all limb arms")
rna=pd.read_table(root/"fetal_limb_dnmt3b_target_rna.tsv.gz")
w=rna.groupby(["group","gsm","target","inside"]).coverage.mean().unstack()
ratio=(w[True]/w[False]).unstack()
for (group,gsm),r in ratio.iterrows():
    color=colors[1] if group=="deltaDNMT3B" else colors[0] if group.startswith("WT") else "#72818c"
    axes[4].plot([0,1],[r[1],r[2]],marker="o",ms=2.8,lw=.8,alpha=.8,color=color)
axes[4].set(xticks=[0,1],xticklabels=["Site 1","Site 2"],ylabel="Target / rest of exon",title="(e) Dnmt3b RNA coverage",xlim=(-.2,1.2))
dna=pd.read_table(root/"fetal_limb_dnmt3b_target_coverage.tsv")
for k,region in enumerate(["target_1","between","target_2"]):
    for j,group in enumerate(["WT","KO"]):
        v=dna[(dna.region==region)&(dna.filename_group==group)].groupby("gsm").depth.median()
        axes[5].scatter(k+.24*(j-.5)+np.array([-.035,.035]),v,color=colors[j],s=18)
axes[5].set(xticks=[0,1,2],xticklabels=["Site 1","Between","Site 2"],ylabel="CpG read depth",ylim=(0,35),title="(f) Dnmt3b WGBS coverage")
for ax in axes:
    ax.spines[["top","right"]].set_visible(False)
    ax.title.set_fontsize(8)
    ax.tick_params(labelsize=7)
    ax.xaxis.label.set_size(8)
    ax.yaxis.label.set_size(8)
for ext in ("svg","pdf"):fig.savefig(root/("fetal_limb_dnmt3b_figure."+ext))
