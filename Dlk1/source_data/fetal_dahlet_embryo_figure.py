"""Comparison of strand-resolved domain RNA and DMR methylation after Dnmt loss."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
dna=pd.read_table(root/"fetal_dahlet_embryo_dmr.tsv")
rna=pd.read_table(root/"fetal_dahlet_embryo_domain_rna.tsv")
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(7.1,6.2),layout="constrained")
colors={"WT":"#167579","D1KO":"#9d532e","DKO":"#73588b"}
for j,region in enumerate(["Dlk1","IG","Gtl2"]):
    g=dna[dna.region==region].pivot(index="pos0",columns=["group","gsm"],values="pct").dropna()
    for i,grp in enumerate(colors):
        a.scatter(j+(i-1)*.23+np.array([-.035,.035]),g[grp].mean(),s=20,color=colors[grp],label=grp if j==0 else None)
a.set(xticks=[0,1,2],xticklabels=["Dlk1","Intergenic","Gtl2"],ylabel="Mean protection (%)",title="(a) Shared CpGs in E8.5 embryos",ylim=(-3,69))
a.legend(fontsize=7,frameon=False,ncol=3,loc="upper left")
for i,(gene,track) in enumerate([("Dlk1","Forward"),("Meg3","Forward"),("Rtl1","Reverse"),("Rtl1","Forward")]):
    for j,(ko,wt) in enumerate([("D1KO","D1WT"),("DKO","D3abWT")]):
        s=rna[(rna.gene==gene)&(rna.strand_track==track)]
        v=s.loc[s.group==ko,"coverage"]/s.loc[s.group==wt,"coverage"].mean()
        b.scatter(np.full(len(v),i+(j-.5)*.24)+(np.arange(len(v))-(len(v)-1)/2)*.025,v,s=12,alpha=.85,color=colors[ko])
b.axhline(1,lw=.8,ls=":",color=".45")
b.set(xticks=range(4),xticklabels=["Dlk1","Meg3","Rtl1\nsense","Rtl1\nantisense"],yscale="log",ylabel="Coverage / arm-specific WT mean",title="(b) Strand-specific exonic RNA")
controls=pd.read_table(root/"fetal_dahlet_rtl1_strand_background.tsv")
groups=["D1WT","D1KO","D3abWT","DKO"]
for j,group in enumerate(groups):
    g=controls[controls.group==group]
    shifts=np.linspace(-.12,.12,len(g))
    for offset,(_,row) in zip(shifts,g.iterrows()):
        x=j+offset
        c.plot([x,x],[row.control_max,row.Rtl1],color=".75",lw=.8,zorder=1)
        c.scatter(x,row.control_max,color=".45",s=13,marker="_",zorder=2)
        c.scatter(x,row.Rtl1,color=colors.get(group,colors["WT"]),s=13,zorder=3)
c.set(yscale="log",xticks=range(4),xticklabels=groups,ylabel="Reverse / forward coverage (%)",title="(c) Rtl1 and local strand controls")
edges=pd.read_table(root/"fetal_dahlet_rtl1_independent_junctions.tsv")
for i,(field,target) in enumerate([("coding",109603181),("upstream_exon",109604372)]):
    for j,study in enumerate(["SRP045440","SRP201807"]):
        g=edges[(edges.feature==field)&(edges.study==study)]
        count=g.loc[g.donor1==target,"reads"].sum()
        total=g.reads.sum()
        x=i*2.7+j
        d.bar(x,100*count/total,color="#3c687d",width=.78)
        d.text(x,100*count/total+2,f"{count}/{total}",fontsize=8,ha="center")
d.set(xticks=[0,1,2.7,3.7],xticklabels=["E8.5","E11.5","E8.5","E11.5"],ylim=(0,106),
      ylabel="Junction reads using model donor (%)",title="(d) Predicted Rtl1 model, two junctions")
d.set_xlabel("Into coding exon         Into upstream exon",fontsize=8)
for ax in (a,b,c,d):
    ax.spines[["top","right"]].set_visible(False)
    ax.title.set_fontsize(9)
    ax.tick_params(labelsize=8)
for ext in ("svg","pdf"):fig.savefig(root/("fetal_dahlet_embryo_figure."+ext))
