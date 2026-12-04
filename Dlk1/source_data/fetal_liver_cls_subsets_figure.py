"""Dlk1 assignment across fixed transcript subsets and effective-length crossovers."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
stem="fetal_liver_cls_subsets"
t=pd.read_table(root/(stem+".tsv"))
ctrl=pd.read_table(root/(stem+"_length_controls.tsv"))
u=t.groupby(["subset","C_models","C2_models"],as_index=False).agg(error=("absolute_error","mean"),correct=("predicted",lambda z:sum(z>50)))
assert len(u)==64 and t.groupby("bam").compatible.nunique().eq(1).all()
def suffix(i):return f"anchTM_000000343{i}"
Cs=[634,640,650];C2s=[636,639,661]
fig,axes=plt.subplots(3,2,figsize=(8,8.5),layout="constrained")
a,b,c,d,e,f=axes.ravel()
for i,k in enumerate(["native",*[suffix(j) for j in Cs+C2s]]):
    errors=t.loc[t.subset.eq(k),"absolute_error"]
    a.scatter(np.linspace(i-.12,i+.12,len(errors)),errors,color=".65",s=10)
    a.plot(i,errors.mean(),"D",color="#785941" if i<4 else "#256b76",ms=5)
a.set(xticks=range(7),xticklabels=["M39",*map(str,Cs+C2s)],ylabel="Absolute error (points)",xlabel="Single model added to M39",title="One model at a time")
pairs=u.query("C_models==1 and C2_models==1")
mat=np.array([[pairs[pairs.subset.map(lambda v:set(v.split(","))=={suffix(i),suffix(j)})].error.item() for j in C2s] for i in Cs])
b.imshow(mat,vmin=0,vmax=40,cmap="Blues",aspect="auto",interpolation="nearest")
for i in range(3):
    for j in range(3):b.text(j,i,f"{mat[i,j]:.1f}",ha="center",va="center",color="white" if mat[i,j]>22 else "black")
b.set(xticks=range(3),xticklabels=C2s,yticks=range(3),yticklabels=Cs,xlabel="Added C2 model",ylabel="Added C model",title="Mean error for each C / C2 pair")
for size,g in u.assign(size=u.C_models+u.C2_models).groupby("size"):
    g=g.sort_values("error")
    c.scatter(size+np.linspace(-.15,.15,len(g)) if len(g)>1 else [size],g.error,c=np.where(g.C2_models>0,"#256b76","#785941"),s=14)
c.set(xticks=range(7),xlabel="Models added",ylabel="Mean absolute error (points)",title="All 64 catalogues")
for i,k in enumerate([634,650]):
    g=u[u.subset.map(lambda v:set(v.split(","))=={suffix(k),suffix(639)})]
    natural=g.error.item()
    swapped=ctrl[ctrl.subset.str.startswith(suffix(k)+",")].absolute_error.mean()
    ys=[natural,swapped] if k==634 else [swapped,natural]
    d.plot([0,1],ys,marker="o",color=["#256b76","#785941"][i],label=f"C {k} compatibility")
d.set(xticks=[0,1],xticklabels=["C 634","C 650"],xlabel="Effective length supplied",ylabel="Mean absolute error (points)",title="Fixed C2 model 639")
d.legend(fontsize=7,frameon=False)
steps=pd.read_table(root/"fetal_liver_cls_length_steps.tsv")
p=steps.pivot(index=["bam","C_model"],columns=["fit_length","output_length"],values="predicted")
for i,model in enumerate([suffix(634),suffix(650)]):
    z=p.xs(model,level="C_model")
    output_only=z[1318,1318]-z[1318,1276]
    fit_only=z[1318,1318]-z[1276,1318]
    for j in range(len(z)):
        e.plot([i-.15,i+.15],[output_only.iloc[j],fit_only.iloc[j]],color="#256b76",alpha=.6,marker="o",ms=2,lw=.8)
e.set(xticks=[-.15,.15,.85,1.15],xticklabels=["Output","Fit","Output","Fit"],xlim=(-.35,1.35),
      xlabel="C 634                         C 650",ylabel="C2 share change (points)",title="Where length affects the estimate")
sup=pd.read_table(root/"fetal_liver_cls_length_steps_start_support.tsv").sort_values(["tissue","compatible_C634"])
for i,r in enumerate(sup.itertuples()):
    f.plot([r.distinguish_starts,r.compatible_C650_and_C2639],[i,i],color=".8",lw=.8)
    f.scatter(r.distinguish_starts,i,s=16,color="#785941",label="Distinguish C starts" if i==0 else None)
    f.scatter(r.compatible_C650_and_C2639,i,s=16,color="#256b76",label="Fit C 650 and C2 639" if i==0 else None)
f.set(yticks=np.arange(len(sup)),yticklabels=[r.bam[-3:] for r in sup.itertuples()],xlabel="Fragments (log scale)",title="Compatibility at the two starts")
f.set_xscale("log")
f.legend(fontsize=6,frameon=False,loc="upper center",bbox_to_anchor=(.5,-.28),ncol=2)
for ax,letter in zip(axes.ravel(),"abcdef"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+ext))
