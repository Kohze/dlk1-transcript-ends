from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.right":False,"axes.spines.top":False})
fig,axs=plt.subplots(2,2,figsize=(8.1,5.1),layout="constrained")
a,b,c,d=axs.flat
counts=pd.read_table(root/"fetal_dlk1_prenatal_species_counts.tsv.gz").query("tissue=='liver' and Cfar>=10")
colors=["#126a71","#a84b35"]
for i,(sp,color) in enumerate(zip(["human","mouse"],colors)):
    vals=np.sort(counts[counts.species==sp].C2_pct)
    a.scatter(np.random.default_rng(i).uniform(-.14,.14,len(vals))+i,vals,s=14,alpha=.72,color=color)
    a.plot([i-.22,i+.22],[np.median(vals)]*2,color="black",lw=1.6)
a.set(xticks=[0,1],xticklabels=["Human (16)","Mouse (38)"],xlim=(-.5,1.5),ylim=(0,100),ylabel="225 / (219 + 225) reads (%)")
f=pd.read_table(root/"fetal_dlk1_human_adrenal_fragments.tsv").query("anchor==15 and donor0==100734428")
for i,length in enumerate([219,225,303]):
    vals=f[f.acceptor0==100734428+length].set_index("experiment").fragments.reindex(sorted(f.experiment.unique()),fill_value=0)
    b.scatter(i+np.linspace(-.14,.14,4),vals,color="#126a71",s=27)
b.set(xticks=[0,1,2],xticklabels=["219","225","303"],xlabel="Excised bases",ylabel="Distinct fragments per library",ylim=(-.6,11))
for i,(length,last) in enumerate([(219,301),(225,303),(303,329)]):
    c.plot([205,383],[i,i],color="#aebbc3",lw=3)
    c.plot([304,327],[i,i],color="#126a71",lw=9,solid_capstyle="butt")
    c.plot([229,last],[i,i],color="#a84b35",lw=5,solid_capstyle="butt")
c.set(yticks=[0,1,2],yticklabels=["219 nt","225 nt","303 nt"],xlabel="Canonical human residue",ylim=(2.65,-.6))
c.text(.01,.02,"Deletion",color="#a84b35",transform=c.transAxes)
c.text(.26,.02,"Membrane helix",color="#126a71",transform=c.transAxes)
t=pd.read_table(root/"fetal_dlk1_liver_longread_support.tsv")
for i,sp in enumerate(["hg38","mm10"]):
    for j,length in enumerate([219,225,303]):
        z=t[(t.genome==sp)&(t.excised_bases==length)]
        d.text(j,i,f"{len(z)} ({z.exact15.sum()})",ha="center",va="center",weight="bold",color=colors[i])
d.set(xlim=(-.5,2.5),ylim=(1.5,-.5),xticks=[0,1,2],xticklabels=["219","225","303"],yticks=[0,1],yticklabels=["Human","Mouse"],xlabel="Excised bases")
for ax,title in zip(axs.flat,["a   Prenatal liver acceptor choice","b   Human fetal adrenal RNA","c   Projected protein deletions","d   Embryonic liver long reads"]):
    ax.set_title(title,loc="left",weight="bold",fontsize=11)
for ext in ["pdf","svg"]:fig.savefig(root/("fetal_dlk1_mechanism_figure."+ext))
