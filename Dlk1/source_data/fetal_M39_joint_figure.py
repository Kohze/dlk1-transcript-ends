"""Compare end assignments and splice estimates with and without junction evidence."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
scores=pd.read_table(root/'fetal_M39_joint_scores.tsv').query("model=='both ends'").sort_values(['tissue','age','bam'])
weights=pd.read_table(root/'fetal_M39_joint_fold_weights.tsv').query('end==109460622')
masked=pd.read_table(root/'fetal_M39_joint_masked.tsv').query("model=='both' and mask_length=='conditioned' and initial==1").set_index('bam').loc[scores.bam]
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.8),sharey=True,layout='constrained')
for j,r in enumerate(scores.itertuples()):
    vals=weights[weights.bam.eq(r.bam)].sort_values('fold').share*100
    a.hlines(j,vals.min(),vals.max(),color='.65',lw=1)
    a.scatter(vals,j+np.linspace(-.11,.11,len(vals)),s=12,color='#226a6c')
    m=masked.loc[r.bam]
    b.hlines(j,min(m.observed,r.c2_pred),m.predicted,color='.75',lw=.8)
    for x,marker,color,label in [(m.observed,'o','#303030','Observed'),(r.c2_pred,'|','#a14e2e','Fold prediction'),(m.predicted,'^','#226a6c','Junctions masked')]:
        b.scatter(x,j,marker=marker,color=color,s=28,label=label if j==0 else None)
labels=[f'{r.tissue.capitalize()} E{r.age} ({r.bam[-3:]})' for r in scores.itertuples()]
a.set(yticks=np.arange(8),yticklabels=labels,ylim=(7.5,-.5),xlim=(0,103),xlabel='C2 assigned to brain-supported end (%)')
b.set(xlim=(74,102),xlabel='C2 among C and C2 (%)')
a.set_title('a   End assignment across folds',loc='left',fontweight='bold')
b.set_title('b   Junction evidence and C2 use',loc='left',fontweight='bold')
b.legend(loc='lower center',bbox_to_anchor=(.5,-.35),frameon=False,ncol=2,fontsize=7)
for ext in ['pdf','svg']: fig.savefig(root/f'fetal_M39_joint_figure.{ext}')
