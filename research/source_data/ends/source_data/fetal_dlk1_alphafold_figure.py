"""Render predicted sulfur geometry against the crystal and confidence controls."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
data=pd.read_table(root/'dlk1_alphafold/structure_comparison.tsv')
forms=['reference','del219','del225','del303']
labels=['Reference','219 nt','225 nt','303 nt']
fig,axes=plt.subplots(2,2,figsize=(8,5.4),layout='constrained')
plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
a,b,c,d=axes.flat
for i,(res,aa) in enumerate([(233,233),(233,306),(231,306),(229,330)]):
    a.plot([217,res],[i,i],color='#a1aaa9',lw=2)
    a.scatter([217,res],[i,i],c=['#394e60','#aa513c'],s=33,zorder=3)
    a.text(res+.6,i,f'Cys{aa}',va='center',fontsize=8)
a.set(xlim=(215,240),yticks=range(4),yticklabels=labels,ylim=(3.55,-.55),xlabel='Position in projected protein')
for ax,col,yl in [(b,'specified_pair_distance_A','Sulfur separation (angstroms)'),(c,'specified_pair_pae','Mean pairwise PAE (angstroms)'),(d,'EGF5_RMSD_A','EGF5 backbone RMSD (angstroms)')]:
    for i,form in enumerate(forms):
        t=data[data.form==form]
        local=t[t.source=='local_AF2_ptm']
        if len(local):ax.scatter(i+np.linspace(-.10,.10,len(local)),local[col],s=22,color='#157474',label='Local models' if i==0 else None)
        mature=t[t.source=='local_AF2_mature']
        if len(mature):ax.scatter(i+.09+np.linspace(.01,.12,len(mature)),mature[col],marker='x',s=24,color='#765084',label='Signal peptide removed' if i==1 else None)
        public=t[t.source=='AFDB_v6']
        if len(public):ax.scatter([i+.30],public[col],marker='D',s=24,facecolors='none',edgecolors='#a54b37',label='AlphaFold DB' if i==0 else None)
    ax.set(xticks=range(4),xticklabels=labels,xlim=(-.5,3.55),ylabel=yl)
b.axhline(2.03,ls=':',color='#66757a',lw=1)
handles,names=b.get_legend_handles_labels()
fig.legend(handles,names,frameon=False,fontsize=8,ncol=3,loc='outside lower center')
for ax,t in zip(axes.flat,['a   Junction and candidate cysteines','b   Cys217 and the specified partner','c   Uncertainty in partner placement','d   Agreement with receptor-bound EGF5']):
    ax.set_title(t,loc='left',weight='bold',fontsize=10);ax.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']:fig.savefig(root/('fetal_dlk1_alphafold_figure.'+ext))
