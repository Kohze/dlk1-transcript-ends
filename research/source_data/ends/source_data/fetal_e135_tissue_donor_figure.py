"""Compare conditional and all-acceptor C2 shares at E13.5."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/"fetal_e135_tissue_donor_contrasts.tsv")
spec=pd.read_table(root/"fetal_e135_tissue_donor_specimens.tsv")
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(2,2,figsize=(7.1,5.4),layout="constrained",gridspec_kw={"height_ratios":[1.45,1]})
a,b=axes[0]
studies=["ENCODE","SRP110806","ERP108893"]
for i,study in enumerate(studies):
    g=spec[spec.study.eq(study)]
    for j,(key,label,color) in enumerate([("within","Among C and C2","#a24d29"),("C2_share","Among all donor reads","#19666a")]):
        sub=g.groupby("tissue")[key].mean()
        dif=100*(sub.liver-sub.forebrain)
        paired=data[data.study.eq(study)][key]
        y=i+(j-.5)*.24
        a.hlines(y,paired.min(),paired.max(),color=color,lw=.8)
        a.scatter(dif,y,color=color,s=20,label=label if i==0 else None)
    pairs=data[data.study.eq(study)]
    for j,(key,label,color) in enumerate([("within_component","Choice within C pair","#a24d29"),("pair_component","Share entering C pair","#19666a"),("C2_share","Net C2 difference","#333333")]):
        b.scatter(pairs[key].mean(),i+(j-1)*.16,color=color,s=22,marker=["s","^","o"][j],label=label if i==0 else None)
for ax in (a,b):
    ax.axvline(0,color=".55",ls=":",lw=.8)
    ax.set(yticks=np.arange(3),yticklabels=studies,ylim=(2.95,-.5),xlabel="Liver minus forebrain (percentage points)")
    ax.legend(loc="lower left",frameon=False,fontsize=6.5)
a.set_title("a   C2 share under two denominators",loc="left",fontsize=9,fontweight="bold")
b.set_title("b   Partition of the tissue difference",loc="left",fontsize=9,fontweight="bold")
prenatal=pd.read_table(root/"fetal_prenatal_tissue_donor_contrasts.tsv")
ages=np.arange(11.5,19)
for ax,key,title in zip(axes[1],["within","all_donor"],["c   Among C and C2","d   Among all donor reads"]):
    frame=prenatal.query("minimum==1").pivot(index="study",columns="age",values=key).reindex(index=studies,columns=ages)
    cmap=plt.get_cmap("BrBG").copy()
    cmap.set_bad("#eeeeee")
    ax.imshow(frame.values,aspect="auto",cmap=cmap,vmin=-24,vmax=24)
    for i,study in enumerate(studies):
        deep=prenatal.query("study==@study and minimum==20").age
        for j,age in enumerate(ages):
            value=frame.loc[study,age]
            if np.isfinite(value):
                ax.text(j,i,f"{value:+.1f}",ha="center",va="center",fontsize=6,
                        fontweight="bold" if age in deep.values else "normal",
                        color="white" if abs(value)>13 else "#181818")
    ax.set(yticks=range(3),yticklabels=studies,xticks=range(len(ages)),xticklabels=[f"E{x}" for x in ages])
    ax.tick_params(axis="x",rotation=45,labelsize=7)
    ax.set_title(title,loc="left",fontweight="bold",fontsize=9)
for ext in ("pdf","svg"):
    fig.savefig(root/f"fetal_e135_tissue_donor_figure.{ext}")

