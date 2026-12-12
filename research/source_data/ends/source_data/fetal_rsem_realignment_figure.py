"""Compare native and augmented RSEM references for each fixed library."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
p=Path(__file__).resolve().parent
t=pd.read_table(p/"dlk1_rsem_check/benchmark.tsv")
with plt.rc_context({'font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'}):
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.8),sharey=True,layout="constrained")
    for ax,model,letter in zip(axes,["M21","M39"],"ab"):
        for _,g in t[t.model.isin([model,model+"_plus6"])].groupby("bam"):
            g=g.set_index("model")
            color={"liver":"#197577","forebrain":"#97452d"}[g.tissue.iloc[0]]
            ax.plot([0,1,2],[g.at[model,"rsem_pct"],g.at[model+"_plus6","rsem_pct"],g.junction_pct.iloc[0]],".-",lw=1,color=color,alpha=.8)
        ax.axhline(50,ls=":",color=".45",lw=.8)
        ax.set(xticks=[0,1,2],xticklabels=["Native","Six models\nadded","Junction\nreads"],xlim=(-.2,2.2),ylim=(0,100))
        ax.set_title(f"{letter}   {model} reference",loc="left",weight="bold")
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel("C2 share among C and C2 (%)")
    for ext in ["pdf","svg"]:fig.savefig(p/("fetal_rsem_realignment_figure."+ext))
