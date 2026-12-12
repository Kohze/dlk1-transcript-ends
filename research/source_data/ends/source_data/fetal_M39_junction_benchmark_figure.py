"""Read-level predictive errors for the Dlk1 proximal-end model versus counts alone."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
s=pd.read_table(root/'fetal_M39_junction_benchmark_scores.tsv')
w=s.pivot(index=['tissue','age','bam','n'],columns='model',values='brier').sort_index()
folds=pd.read_table(root/'fetal_M39_junction_benchmark_folds.tsv').query("model=='Joint ends' and n>0")
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,axes=plt.subplots(2,2,figsize=(7.1,5.6),layout='constrained',gridspec_kw={'height_ratios':[1.2,1]})
a,b=axes[0]
y=np.arange(len(w))
for j,(key,label,color,marker) in enumerate([('Training junctions','Other folds','#276968','o'),('Other replicate','Other library','#a44821','s')]):
    a.scatter(100*(w['Joint ends']-w[key]),y+(j-.5)*.24,s=17,color=color,marker=marker,label=label)
a.axvline(0,color='.55',lw=.8,ls=':')
a.set(yticks=y,yticklabels=[f'{t.capitalize()} E{age} ({bam[-3:]}, {n})' for t,age,bam,n in w.index],ylim=(7.8,-.6),xlabel='100 × (joint model − count benchmark)\nBrier score difference')
a.legend(frameon=False,fontsize=7)
a.set_title('a   Error relative to junction counts',loc='left',fontweight='bold')
for color,tissue in [('#276968','liver'),('#a44821','forebrain')]:
    v=folds[folds.tissue.eq(tissue)]
    b.scatter(100*v.predicted,100*v.test_C2/v.n,s=7+2*np.sqrt(v.n),color=color,alpha=.72,label=tissue.capitalize())
b.plot([0,100],[0,100],lw=.8,color='.55',ls=':',zorder=0)
b.set(xlim=(50,103),ylim=(-3,104),xlabel='Predicted C2 share (%)',ylabel='Held-out fold C2 share (%)')
b.legend(frameon=False,fontsize=7,loc='lower left')
b.set_title('b   Individual test folds',loc='left',fontweight='bold')
contrasts=pd.read_table(root/'fetal_M39_tissue_contrasts.tsv')
keys=['Junction reads','Archived RSEM','M39_native','M39_C2_109460381','M39_C2_109460622','both']
labels=['Junction reads','Archived RSEM','Native M39','M39 + end 381','M39 + end 622','M39 + both ends']
for ax,age,letter in zip(axes[1],[12.5,15.5],'cd'):
    data=contrasts[contrasts.age.eq(age)].set_index('model').loc[keys]
    y=np.arange(len(keys))
    ax.hlines(y,data.min_pair,data.max_pair,color='.55',lw=1)
    ax.scatter(data.difference,y,color='#276968',s=18,zorder=3)
    ax.axvline(0,color='.55',ls=':',lw=.8)
    ax.set(yticks=y,yticklabels=labels,ylim=(5.6,-.6),xlim=(-44,19),
           xlabel='Liver minus forebrain C2 share (pp)')
    ax.set_title(f'{letter}   Tissue contrast at E{age}',loc='left',fontweight='bold')
for ext in ['pdf','svg']: fig.savefig(root/f'fetal_M39_junction_benchmark_figure.{ext}')
