"""Comparison of donor-dependent acceptor choice in E11.5 embryos and sorted liver."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
rank=pd.read_table(root/"fetal_embryo_donor_geometry_rank.tsv")
liver=pd.read_table(root/"fetal_embryo_donor_geometry_sorted_samples.tsv.gz")
placements=pd.read_table(root/"fetal_embryo_full_read_geometry_specificity.tsv.gz")
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
fig,grid=plt.subplots(2,2,figsize=(8.6,6),layout="constrained")
axes=grid.ravel()
teal="#00766c"
for ax,label,title in zip(axes,"abc",["Whole embryos","Sorted liver","Continuous genome match"]):
    ax.set_title(label+"   "+title,loc="left",weight="bold",fontsize=10)
ax=axes[0]
for i,depth in enumerate([5,10,20]):
    df=rank.query("depth==@depth and ambiguous_edges_20==0").sort_values("median_delta",ascending=False).reset_index(drop=True)
    order=df.index[df.genes=="Dlk1"][0]
    ax.scatter(i+np.linspace(-.14,.14,len(df)),df.median_delta,color="#aab4bb",s=13)
    ax.scatter(i+np.linspace(-.14,.14,len(df))[order],df.iloc[order].median_delta,color=teal,s=32,zorder=3)
    ax.text(i,.96,f"{order+1}/{len(df)}",transform=ax.get_xaxis_transform(),ha="center",va="top",color=teal)
ax.axhline(0,color=".65",ls=":",lw=.8)
ax.set(xticks=range(3),xticklabels=["5","10","20"],xlabel="Minimum reads per donor",ylabel="Median donor contrast (pp)")
ax=axes[1]
genes=["Dlk1","Tcf19","Aurkaip1","Ntmt1"]
for i,gene in enumerate(genes):
    sub=liver.query("genes==@gene and platform=='GPL13112' and dn>=10 and cn>=10").sort_values("delta")
    color=teal if i==0 else "#667786"
    ax.scatter(i+np.linspace(-.14,.14,len(sub)),sub.delta,color=color,s=15,alpha=.7)
    ax.plot([i-.25,i+.25],[sub.delta.median()]*2,color="#202a33",lw=1.6)
ax.axhline(0,color=".65",ls=":",lw=.8)
ax.set(xticks=range(4),xticklabels=genes,ylabel="Library donor contrast (pp)")
ax.tick_params(axis="x",labelrotation=25)
ax=axes[2]
for i,((gene,d,a),grp) in enumerate(placements.groupby(["gene","donor1","acceptor1"],sort=True)):
    ax.hlines(i,12,138,color="#cbd2d5",lw=1.5)
    z=grp[grp.genomic>0]
    ax.scatter(z.anchor,[i]*len(z),s=9,color="#ad5336")
ax.set(yticks=range(10),yticklabels=[f"Dlk1 {i+1}" for i in range(8)]+["Ubb 1","Ubb 2"],xlabel="Bases upstream of gap\nin a 150-base read",xlim=(8,142))
ax.invert_yaxis()
ax=axes[3]
ax.set_title("d   Equal-depth resampling",loc="left",weight="bold",fontsize=10)
res=pd.read_table(root/"fetal_embryo_geometry_rarefaction.tsv").nlargest(6,"median_observed").reset_index(drop=True)
for i,r in res.iterrows():
    color=teal if r.genes=="Dlk1" else "#667786"
    ax.plot([r.rarefied_low,r.rarefied_high],[i,i],color=color,lw=1.5)
    ax.scatter(r.rarefied_median,i,s=22,color=color)
    ax.scatter(r.median_observed,i+.16,marker="d",s=20,facecolors="white",edgecolors=color)
ax.set(yticks=range(len(res)),yticklabels=res.genes,xlabel="Median donor contrast (pp)")
ax.axvline(0,color=".65",ls=":",lw=.8)
ax.invert_yaxis()
for ext in ["pdf","svg"]: fig.savefig(root/("fetal_embryo_geometry_figure."+ext))
