"""Main DLK1 RNA and structure figures. Coordinates use canonical human residue numbers."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def finish(fig,out,n):
    for ext in ["pdf","svg"]:
        fig.savefig(out/f"figure_{n}.{ext}")
    plt.close(fig)

def rna(root,out):
    d=pd.read_table(root/"fetal_dlk1_upstream_counts.tsv.gz")
    t=pd.read_table(root/"fetal_dlk1_upstream_contrasts.tsv",dtype={"numerator":str})
    fig,(a,b,c)=plt.subplots(1,3,figsize=(8.4,3.3),layout="constrained")
    pairs=d[d.three>=10].pivot(index="SUBJID",columns="SMTSD",values="percent303").dropna()
    for x,y in pairs[["Adrenal Gland","Pituitary"]].itertuples(index=False,name=None):
        a.plot([0,1],[x,y],".-",lw=.65,color="#147879" if y>x else ("#a94e37" if y<x else "#555555"),alpha=.7)
    diff=pairs["Pituitary"]-pairs["Adrenal Gland"]
    summary=f"{(diff>0).sum()} higher, {(diff<0).sum()} lower, {(diff==0).sum()} tied"
    a.text(.03,.98,summary,transform=a.transAxes,va="top",fontsize=7)
    a.set_ylim(top=pairs.max().max()+5)
    a.set(xticks=[0,1],xticklabels=["Adrenal","Pituitary"],xlim=(-.2,1.2),ylabel="303 / (219 + 225 + 303) reads (%)")
    for ax,group,title in [(b,"same42","Same 42 donors"),(c,"upstream_only","Upstream-selected donors")]:
        ax.axhline(0,color="grey",ls=":",lw=1)
        for i,key in enumerate(["219","225","303"]):
            s=t[(t.group==group)&(t.denominator=="mean_up")&(t.numerator==key)].iloc[0]
            ax.plot([i,i],[s.ci_lo,s.ci_hi],color="#304756",lw=2)
            ax.scatter(i,s.difference,s=32,color="#147879" if key=="303" else "#a94e37",zorder=3)
        ax.set(xticks=[0,1,2],xticklabels=["219","225","303"],xlabel="Excised nucleotides",ylim=(-.76,.25))
    b.set_ylabel("Pituitary minus adrenal\n(reads per 100 upstream reads)")
    for ax,title in zip([a,b,c],["a   Local junction share","b   Same 42 donors","c   Upstream-selected 51"]):
        ax.set_title(title,loc="left",weight="bold",fontsize=9);ax.spines[["top","right"]].set_visible(False)
    finish(fig,out,12)

def structure(root,out):
    src=root/"dlk1_alphafold"
    table=pd.read_table(src/"structure_comparison.tsv")
    fig=plt.figure(figsize=(8,5.4),layout="constrained")
    grid=fig.add_gridspec(2,3,height_ratios=[1,1.05])
    top=[fig.add_subplot(grid[0,i]) for i in range(3)]
    def read(path,chain):
        ans={}
        for line in path.read_text().splitlines():
            if line.startswith("ATOM  ") and line[21]==chain and line[16] in " A":
                ans[int(line[22:26]),line[12:16].strip()]=np.array([float(line[k:k+8]) for k in (30,38,46)])
        return ans
    crystal=read(src/"reference_structures/9D20.pdb","B")
    public=read(src/"reference_structures/AF-P80370-2-F1-model_v6.pdb","A")
    rep=table.query("source=='local_AF2_ptm' and form=='del219'").sort_values("specified_pair_distance_A").iloc[1]
    name=rep.model
    db=table.query("source=='AFDB_v6' and form=='del219'").iloc[0]
    local=read(src/"predictions"/name,"A")
    region=[i for i in range(208,229) if (i,"CA") in crystal]
    target=np.array([crystal[i,"CA"] for i in region])
    _,_,view=np.linalg.svd(target-target.mean(0),full_matrices=False)
    systems=[]
    for coords in [crystal,public,local]:
        base=np.array([coords[i,"CA"] for i in region]);u,_,v=np.linalg.svd((base-base.mean(0)).T@(target-target.mean(0)))
        u[:,-1]*=np.linalg.det(u@v)
        systems.append({k:((x-base.mean(0))@(u@v)@view.T)[:2] for k,x in coords.items()})
    for i,(ax,coords,title) in enumerate(zip(top,systems,["a   Native crystal","b   219 nt, AlphaFold DB","c   219 nt, local AlphaFold2"])):
        for start,end,color in [(208,228,"#405969"),(228,235,"#15807e")]:
            line=np.array([coords[j,"CA"] for j in range(start,end+1)])
            ax.plot(*line.T,lw=2,color=color)
        for j in [217,233]:
            line=np.array([coords[j,el] for el in ["CA","CB","SG"]])
            ax.plot(*line.T,color="#925823",lw=1.6);ax.scatter(*line[-1],s=22,color="#e1a525",zorder=4)
        line=np.array([coords[j,"SG"] for j in [217,233]])
        ax.plot(*line.T,":",color="#888888",lw=.8)
        distance=np.linalg.norm([crystal,public,local][i][217,'SG']-[crystal,public,local][i][233,'SG'])
        note=f"S-S {distance:.2f} Å"
        if i:
            note+=f"   |   pair PAE {[db,rep][i-1].specified_pair_pae:.1f} Å"
        ax.text(.5,-.025,note,transform=ax.transAxes,ha="center",va="top",fontsize=8)
        ax.set_title(title,weight="bold",fontsize=9);ax.set_aspect("equal");ax.axis("off")
    points=np.vstack([np.array([c[i,'CA'] for i in range(208,236)]) for c in systems])
    for ax in top:ax.set_xlim(points[:,0].min()-3,points[:,0].max()+3);ax.set_ylim(points[:,1].min()-3,points[:,1].max()+3)
    axs=[fig.add_subplot(grid[1,i]) for i in range(3)]
    forms=["reference","del219","del225","del303"]
    for ax,col,title,yl in zip(axs,["specified_pair_distance_A","specified_pair_pae","EGF5_RMSD_A"],["d   Sulfur separation","e   Pair placement error","f   EGF5 crystal agreement"],["Distance (Å)","Predicted aligned error (Å)","Cα RMSD (Å)"]):
        for i,form in enumerate(forms):
            for source,dx,mark,color in [("local_AF2_ptm",-.10,"o","#147879"),("local_AF2_mature",.09,"x","#78518b"),("AFDB_v6",.28,"D","#ac4e36")]:
                z=table[(table.form==form)&(table.source==source)]
                if len(z):ax.scatter(i+dx+np.linspace(-.06,.06,len(z)),z[col],s=18,marker=mark,color=color)
        ax.set(xticks=range(4),xticklabels=["Ref.","219","225","303"],xlabel="Excised nucleotides",ylabel=yl)
        ax.set_title(title,weight="bold",fontsize=9);ax.spines[["top","right"]].set_visible(False)
    axs[0].axhline(2.03,color="grey",ls=":",lw=1)
    axs[0].text(.03,.12,"Crystal: 2.03 Å",transform=axs[0].transAxes,fontsize=7)
    from matplotlib.lines import Line2D
    handles=[Line2D([],[],ls="",marker=m,color=c,label=s) for m,c,s in [("o","#147879","Local AF2 precursor"),("x","#78518b","Local AF2, signal peptide removed"),("D","#ac4e36","AlphaFold DB")]]
    fig.legend(handles=handles,ncol=3,loc="outside lower center",frameon=False,fontsize=8)
    finish(fig,out,13)
