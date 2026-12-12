"""Show genotype, sampling depth, and splice proportions for every verified forelimb RNA library."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import beta
root=Path(__file__).resolve().parent
def plot():
    df=pd.read_table(root/"fetal_limb_rna_junction_counts.tsv").query("mate==0 and overhang==15").copy()
    meta=pd.read_table(root/"fetal_limb_rna_coverage.tsv").query("gene=='Dlk1'")
    labs=meta.set_index("gsm").url.str.split("/").str[-1].str.contains("wt-G4",regex=False)
    df["group"]=np.where(df.genotype.eq("deltaDNMT3B"),"KO",np.where(df.gsm.map(labs),"WT G4","WT"))
    df=df.sort_values(["group","rep"],key=lambda x:x.map({"WT":0,"WT G4":1,"KO":2}) if x.name=="group" else x)
    colors={"WT":"#516b88","WT G4":"#13837f","KO":"#b45637"}
    plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
    fig,grid=plt.subplots(2,2,figsize=(8,6),layout="constrained",sharey=True)
    axes=grid.ravel()
    for i,r in enumerate(df.itertuples()):
        color=colors[r.group]
        vals=[(r.D_total,r.C_total+r.D_total),(r.C111+r.C117,r.C_total),(r.D111+r.D117,r.D_total),(r.C117,r.C111+r.C117)]
        for ax,(x,n) in zip(axes,vals):
            if n==0:
                ax.text(.5,i,"0 fragments",transform=ax.get_yaxis_transform(),ha="center",va="center",color=".45",fontsize=8)
                continue
            lo=0 if x==0 else beta.ppf(.025,x,n-x+1)
            hi=1 if x==n else beta.ppf(.975,x+1,n-x)
            ax.plot([lo*100,hi*100],[i,i],color=color,lw=1.5)
            ax.scatter(x/n*100,i,s=24,color=color,zorder=3)
    axes[0].set_yticks(range(len(df)),[r.gsm+"  "+r.group for r in df.itertuples()])
    axes[0].invert_yaxis()
    for ax,title,xlabel in zip(axes,["a   Donor use","b   C donor","c   D donor","d   C donor, far window"],["D share among eight routes (%)","Far acceptor window (%)","Far acceptor window (%)","Acceptor 117 among 111 and 117 (%)"]):
        ax.set_title(title,loc="left",weight="bold",fontsize=10)
        ax.set(xlabel=xlabel,xlim=(-3,103),xticks=[0,25,50,75,100])
    axes[0].set(xlim=(-.6,20.6),xticks=[0,5,10,15,20])
    axes[1].set(xlim=(44,86),xticks=[45,55,65,75,85])
    axes[3].set(xlim=(59,101),xticks=[60,70,80,90,100])
    for ext in ["pdf","svg"]: fig.savefig(root/("fetal_limb_raw_splice_figure."+ext))
if __name__=="__main__":plot()
