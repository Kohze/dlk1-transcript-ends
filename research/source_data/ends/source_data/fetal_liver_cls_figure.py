"""Plot individual liver endpoint distributions in the pre-capture data."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/"fetal_liver_cls_confirmed.tsv").query('capture == "pre"')
fig=plt.figure(figsize=(7,6.5),layout="constrained")
grid=fig.add_gridspec(3,1,height_ratios=[1,1,.85])
axes=[fig.add_subplot(grid[0])]
axes.append(fig.add_subplot(grid[1],sharex=axes[0]))
for ax,(letter,platform,title) in zip(axes,[("a","ont-Crg","Nanopore"),("b","pacBioSII-Cshl","PacBio")]):
    for route,color,direction in [("C","#7b4173",-1),("C2","#186968",1)]:
        group=data[(data.platform==platform)&(data.route==route)]
        for subset,width,alpha in [(group,1.8,.33),(group[group.adjacent_A8],1,1)]:
            counts=subset.end.value_counts()
            ax.vlines(counts.index-109460622,0,counts.values*direction,color=color,lw=width,alpha=alpha)
        ax.text(.02,.86 if direction==1 else .08,f"{route}   {len(group)} reads",transform=ax.transAxes,color=color)
    ax.axhline(0,color="0.5",lw=.6)
    ax.set_title(f"{letter}    {title}",loc="left",weight="bold")
    ax.spines[["top","right"]].set_visible(False)
    ax.set_ylabel("Reads")
    ax.yaxis.set_major_formatter(lambda x,pos:str(abs(int(x))))
axes[-1].set_xlabel("Aligned RNA end relative to chr12:109460622 (mm10, bases)")
# Draw exons on the spliced RNA scale. The displayed ends are aligned boundaries.
chain=fig.add_subplot(grid[2])
chain.set_title("c    Complete reference-matching liver cDNAs",loc="left",weight="bold")
counts=pd.read_table(root/"fetal_liver_cls_full_chain_counts.tsv").query('platform=="pacBioSII-Cshl"').set_index("route")
for route,y,color,lengths in [("C",1,"#7b4173",[236,64,131,142,286,511]),
                               ("C2",0,"#186968",[236,64,131,142,286,505])]:
    pos=0
    for length in lengths:
        chain.barh(y,length,left=pos,height=.30,color=color,edgecolor="white",linewidth=1)
        pos+=length
    assert pos==counts.loc[route,"reference_length"]
    chain.text(-20,y,route,ha="right",va="center",color=color,weight="bold")
    chain.text(1400,y,f"{pos:,} nt, {counts.loc[route,'exact_transcript_and_tail']} reads",va="center",fontsize=9)
chain.set(xlim=(-65,1810),ylim=(-.5,1.52),yticks=[],xticks=[0,250,500,750,1000,1250],xlabel="Spliced transcript position (bases)")
chain.spines[["top","right","left"]].set_visible(False)
for ext in ["pdf","svg"]:
    fig.savefig(root/f"fetal_liver_cls_figure.{ext}")

