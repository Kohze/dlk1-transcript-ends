"""Compare Tjp2 model predictions for held-out junction reads and masked fits."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
t=pd.read_table(root/"fetal_tjp2_refit_folds.tsv")
m=pd.read_table(root/"fetal_tjp2_refit_masked.tsv").query("initial_high_multiplier==1")
order=["M21","other RefSeq","two RefSeq","all RefSeq","six-base change"]
fig,(a,b)=plt.subplots(1,2,figsize=(8,3.8),layout="constrained")
for i,(bam,v) in enumerate(t.groupby("bam")):
    color=["#176c71","#a35537"][i]
    label=f"Intestine specimen {i+1}"
    for j,key in enumerate(order):
        z=v[v.catalogue==key]
        a.scatter(j+(i-.5)*.24+np.linspace(-.035,.035,len(z)),100*z.predicted_high,
                  color=color,s=15,label=label if j==0 else None)
    z=m[m.bam==bam].set_index("catalogue").loc[["M21","two RefSeq","six-base change"]]
    b.scatter(np.arange(3)+(i-.5)*.16,100*z.masked_high,color=color,s=24)
a.set(xticks=range(5),xticklabels=order,ylabel="Predicted higher-acceptor share (%)")
b.set(xticks=range(3),xticklabels=z.index,ylabel="Predicted higher-acceptor share (%)")
a.legend(frameon=False,fontsize=7)
for ax,title in [(a,"a   Five held-out folds"),(b,"b   Terminal junctions masked in fitting")]:
    ax.set_title(title,loc="left",fontsize=10)
    ax.axhline(100,color=".55",ls=":",lw=.8)
    ax.set_ylim(-3,105)
    ax.tick_params(axis="x",rotation=27,labelsize=8)
    ax.spines[["top","right"]].set_visible(False)
for ext in ["pdf","svg"]:fig.savefig(root/f"fetal_tjp2_refit_figure.{ext}",bbox_inches="tight")
