"""Independent chromosome markers for the discordant GEO forelimb methylome labels."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
raw=pd.read_table(root/"fetal_limb_dnmt3b_marker_reprocessed_windows.tsv")
discovery=pd.read_table(root/"fetal_limb_dnmt3b_forelimb_marker_windows.tsv")
frame=raw.merge(discovery[["chrom","kind","rrbs_separation"]],on=["chrom","kind"],validate="one_to_one")
frame["chromnum"]=frame.chrom.str[3:].astype(int)
frame=frame.sort_values("chromnum")
marker=frame[frame.kind=="marker"]
control=frame[frame.kind=="control"]
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
fig,axes=plt.subplots(1,3,figsize=(10.8,4.2),layout="constrained",gridspec_kw={"width_ratios":[1.25,1.1,1]})
ax=axes[0]
ids=[f"GSM562333{i}" for i in [6,7,8,9]]
heat=ax.imshow(100*marker[[g+"_raw" for g in ids]],vmin=0,vmax=100,aspect="auto",cmap="viridis")
ax.set(xticks=range(4),xticklabels=["3336","3337","3338","3339"],yticks=range(len(marker)),yticklabels=marker.chromnum,xlabel="GSM562 accession suffix",ylabel="Marker chromosome")
fig.colorbar(heat,ax=ax,shrink=.75,label="CpG protection (%)")
ax=axes[1]
ax.plot([-30,100],[-30,100],":",color=".65",lw=1)
for sub,color,name in [(control,"#8d9297","Control"),(marker,"#0a7976","Marker")]:
    ax.scatter(100*sub.rrbs_separation,100*sub.reprocessed_separation,color=color,s=24,label=name)
ax.axhline(0,color=".65",lw=.8)
ax.set(xlabel="Discovery RRBS separation (pp)",ylabel="Reprocessed WGBS separation (pp)")
ax.legend(frameon=False,loc="upper left")
ax=axes[2]
for i,r in enumerate(marker.itertuples()):
    paired=control[control.chrom==r.chrom].iloc[0]
    ax.plot([0,1],[100*paired.reprocessed_difference,100*r.reprocessed_difference],color="#bdc7cc",lw=0.8)
    ax.scatter(0,100*paired.reprocessed_difference,color="#8d9297",s=13)
    ax.scatter(1,100*r.reprocessed_difference,color="#0a7976",s=13)
ax.axhline(0,color=".65",lw=.8)
ax.set(xticks=[0,1],xticklabels=["Control","Marker"],xlim=(-.28,1.28),ylabel="Filename WT minus KO (pp)")
for ax,title in zip(axes,["a   Individual methylomes","b   Independent cohorts","c   Matched chromosomes"]):
    ax.set_title(title,loc="left",weight="bold",fontsize=10)
for ext in ["pdf","svg"]: fig.savefig(root/("fetal_limb_dnmt3b_marker_figure."+ext))
