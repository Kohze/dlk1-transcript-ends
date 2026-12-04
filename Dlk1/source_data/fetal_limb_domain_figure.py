"""Protection and RNA across the Dlk1-Dio3 domain in E11.5 limb."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
dna=pd.read_table(root/"fetal_limb_rna_domain_methylation.tsv")
rna=pd.read_table(root/"fetal_limb_domain_rna.tsv")
colors={"WT":"#147779","KO":"#a24e2d"}
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(7.1,5.6),layout="constrained")
for j,region in enumerate(["Dlk1","IG","Gtl2"]):
    samples=dna.query("study=='GSE185765' and region==@region")
    wide=samples.pivot(index="pos0",columns="gsm",values="value").dropna()
    for i,group in enumerate(["WT","KO"]):
        ids=samples[samples.filename_genotype==group].gsm.unique()
        a.scatter(j+(i-.5)*.24+np.array([-.035,.035]),100*wide[ids].mean(),
                  color=colors[group],s=24,label=group if j==0 else None)
a.set(xticks=[0,1,2],xticklabels=["Dlk1","Intergenic","Gtl2"],ylabel="Mean protection (%)",
      ylim=(-2,66),title="(a) Published DMR windows")
a.legend(frameon=False,fontsize=8,ncol=2,loc="upper left")
genes=["Dlk1","Meg3","Rian","Mirg","Rtl1","Dio3","Dio3os"]
for i,gene in enumerate(genes):
    block=rna[rna.gene==gene]
    wt=block[block.genotype=="wt"].mean_exonic.to_numpy()
    ko=block[block.genotype=="deltaDNMT3B"].mean_exonic.to_numpy()
    all_ratios=(ko[:,None]/wt).flatten()
    b.hlines(i,all_ratios.min(),all_ratios.max(),color="#81949b",lw=1.8)
    b.scatter(ko.mean()/wt.mean(),i,color="#243e48",s=20,zorder=3)
b.axvline(1,lw=.8,ls=":",color=".45")
b.set(xscale="log",xlabel="KO / WT exon coverage",yticks=range(7),yticklabels=genes,
      ylim=(6.5,-.5),title="(b) Domain RNA coverage")
b.set_xticks([.25,.5,1,2,4,8],labels=["0.25","0.5","1","2","4","8"])
def draw_shared(ax, region, positions, studies, labels, title):
    for j, study in enumerate(studies):
        sample = dna.query("region==@region and study==@study and pos0 in @positions")
        values = sample.pivot(index=["gsm","filename_genotype"],columns="pos0",values="value")
        means = values.reindex(columns=positions).dropna().mean(axis=1).reset_index(name="mean")
        for i, group in enumerate(["WT","KO"]):
            observed = means[means.filename_genotype.replace({"3bKO":"KO"})==group]
            offsets = (np.arange(len(observed))-(len(observed)-1)/2)*.07
            ax.scatter(j+(i-.5)*.24+offsets,100*observed["mean"],color=colors[group],s=24)
        if study=="GSE132952":
            inactive=means[~means.filename_genotype.isin(["WT","3bKO"])]
            ax.scatter(j+.36+(np.arange(len(inactive))-.5)*.07,100*inactive["mean"],color="#775197",marker="D",s=20)
    ax.set(xticks=range(len(labels)),xticklabels=labels,ylabel="Mean protection (%)",
           ylim=(-3,61),title=title)
    ax.tick_params(axis="x",labelsize=8)

studies=["GSE185765","GSE60334","GSE132952"]
labels=["Ringel\nlimb","Auclair\nlimb","Nowialis\nembryo"]
draw_shared(c,"Gtl2",[109541296,109541298],studies,labels,"(c) Same two Gtl2 CpGs")
four=dna[(dna.region=="Dlk1") & dna.study.isin(studies[:2])]
positions=four.pivot(index="pos0",columns="gsm",values="value").dropna().index.tolist()
assert len(positions)==4
draw_shared(d,"Dlk1",positions,studies[:2],labels[:2],"(d) Same four Dlk1 CpGs")
for ax in (a,b,c,d):ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/("fetal_limb_domain_figure."+ext))
