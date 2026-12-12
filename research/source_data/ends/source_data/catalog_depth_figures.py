"""Regenerate the two expanded ENCODE read-depth sensitivity plates."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm
root=Path(__file__).resolve().parent
folder=root.parent
catalog=pd.read_table(root/"dlk1_prenatal_inventory_audit.tsv")
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
q=pd.read_table(folder/"coverage_thresholds.tsv")
for i in q.index[q.series=="ENCODE"]:
    s=catalog[catalog.C_far>=q.at[i,"cutoff"]]
    q.loc[i,["n","junction_C2_first","median_junction","n_tpm","opposite","median_tpm"]]=[
        len(s),(s.C2>s.C).sum(),s.junction_pct.median(),s.M21_pct.count(),((s.C2>s.C)&(s.M21_pct<50)).sum(),s.M21_pct.median()]
q["series"]=q.series.replace({"ENCODE_unflagged":"original_panel_unflagged"})
q.to_csv(folder/"coverage_thresholds.tsv",sep="\t",index=False)
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.85),layout="constrained")
for label,color,mark in [("ENCODE","#176b85","o"),("external","#be591c","s")]:
    s=q[q.series==label]
    a.plot(s.cutoff,s.n,marker=mark,color=color,label=label)
    b.plot(s.cutoff,s.median_junction,marker=mark,color=color,label=label+" junction")
s=q[q.series=="ENCODE"]
b.plot(s.cutoff,s.median_tpm,marker="^",color="#687782",label="ENCODE RSEM")
for tag,ax in zip("ab",[a,b]):
    ax.legend(frameon=False,fontsize=7)
    ax.set_xlabel("Minimum C + C2 junction reads")
    ax.text(-.13,1.08,tag,transform=ax.transAxes,fontweight="bold",fontsize=13)
a.set_ylabel("Qualifying specimens");b.set(ylabel="Median C2 share (%)",ylim=(0,100))
for ext in ["pdf","svg"]:fig.savefig(folder/f"figure_2.{ext}",bbox_inches="tight",pad_inches=.12)
plt.close(fig)
d=catalog[catalog.lead_eligible].copy()
n=d.C_far; f=d.C2/n; z=norm.ppf(.975)
d["junction_wilson_lower"]=(f+z*z/(2*n)-z*np.sqrt(f*(1-f)/n+z*z/(4*n*n)))/(1+z*z/n)
d["supported_reversal"]=d.junction_wilson_lower.gt(.5)&d.M21_pct.lt(50)
d.to_csv(folder/"figure_5_source.tsv",sep="\t",index=False)
fig,ax=plt.subplots(figsize=(5.65,3.15),layout="constrained")
ax.scatter(n,100*d.junction_wilson_lower,s=19,alpha=.72,linewidths=0,color="#126381")
ax.axhline(50,color="#65717a",ls="--",lw=.9)
ax.set(xscale="log",xlabel="Informative C + C2 junction reads per specimen",ylabel="Lower bound on C2 share (%)",ylim=(0,100))
for ext in ["pdf","svg"]:fig.savefig(folder/f"figure_5.{ext}")
print(len(d),d.supported_reversal.sum(),100*d.junction_wilson_lower.min())
