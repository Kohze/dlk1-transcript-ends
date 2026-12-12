"""Show direct evidence for the two separated splice choices at Tjp2."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
t=pd.read_table(root/"fetal_tjp2_bam.tsv")
fig,(a,b,c)=plt.subplots(1,3,figsize=(9,3.3),layout="constrained")
for ax,(rep,g) in zip((a,b),t.groupby("replicate")):
    counts=g.set_index("start").fragments
    low=[counts[24193830],counts[24095585]]
    high=[counts[24138833],counts[24095591]]
    ax.bar([0,1],low,color="#ad5a35",label="Low-acceptor model")
    ax.bar([0,1],high,bottom=low,color="#176c71",label="Alternative junction")
    for i,(l,h) in enumerate(zip(low,high)):
        ax.text(i,l+h+2,f"{l} / {h}",ha="center",size=9)
    ax.set(xticks=[0,1],xticklabels=["Upstream choice","Terminal choice"],ylim=(0,105),ylabel="Junction-spanning fragments")
    ax.set_title(f"{'ab'[rep-1]}   Intestine E16.5, specimen {rep}",loc="left",fontsize=10)
    ax.spines[["top","right"]].set_visible(False)
a.legend(frameon=False,fontsize=7)
models=pd.read_table(root/"fetal_tjp2_catalogues.tsv")
labels=["M21","M39","RefSeq mm10"]
combos=["U1,T1","U1,T2","U2,T1","U2,T2"]
counts=pd.crosstab(models.catalogue,models.junctions).reindex(index=labels,columns=combos,fill_value=0)
c.imshow(counts,cmap="Blues",aspect="auto",vmin=0,vmax=counts.max().max())
for i in range(len(labels)):
    for j in range(len(combos)):
        n=counts.iloc[i,j]
        c.text(j,i,str(n),ha="center",va="center",color="white" if n>7 else "black")
c.set(yticks=range(3),yticklabels=labels,xticks=range(4),xticklabels=combos,xlabel="Upstream, terminal junction")
c.tick_params(axis="x",rotation=45)
c.set_title("c   Annotated combinations",loc="left",fontsize=10)
for ext in ["pdf","svg"]:fig.savefig(root/f"fetal_tjp2_figure.{ext}",bbox_inches="tight")
