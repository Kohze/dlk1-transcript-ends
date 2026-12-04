"""Plot the reach of fetal junction-identified pairs across the candidate RNA ends."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
d=pd.read_table(root/'fetal_paired_support.tsv').sort_values(['tissue','age','replicate','route'])
f=pd.read_table(root/'fetal_paired_fragments.tsv.gz')
base=109460000
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.55),layout='constrained',gridspec_kw={'width_ratios':[1.15,1]})
colors={'C':'#a25435','C2':'#00736f'}
for j,(bam,group) in enumerate(d.groupby('bam',sort=False)):
    for row in group.itertuples():
        y=j+(-.13 if row.route=='C' else .13)
        x=row.furthest-base
        a.plot([117,x],[y,y],color=colors[row.route],lw=1)
        a.scatter(x,y,s=14,marker='o' if row.route=='C' else 's',color=colors[row.route],label=row.route if j==0 else None)
labels=[f'{r.tissue.capitalize()}  E{r.age:g}  #{r.replicate}' for r in d.drop_duplicates('bam').itertuples()]
a.set(yticks=np.arange(8),yticklabels=labels,ylim=(7.55,-.6),xlabel='Furthest mate end',title='(a) Reach of junction-linked pairs')
a.legend(frameon=False,fontsize=7,loc='upper right')
for route,color in colors.items():
    ends=np.sort(f.loc[(f.bam=='ENCFF857IHR')&(f.route==route)&(f.end>0),'end'].values-base)
    pos=np.arange(200,640)
    b.step(pos,100*(len(ends)-np.searchsorted(ends,pos))/len(ends),where='post',color=color,lw=1.6,label=f'{route}  (n = {len(ends):,})')
b.set(xlabel='Mate end threshold',ylabel='Terminal mates reaching threshold (%)',title='(b) E14.5 liver, replicate 2',ylim=(-3,104))
b.legend(frameon=False,fontsize=7,loc='upper right')
for ax in (a,b):
    for x in (381,622):ax.axvline(x,color='.5',lw=.8,ls=':',zorder=0)
    ax.set_xticks([200,300,381,500,622]);ax.set_xlim(105 if ax==a else 195,650)
    ax.spines[['right','top']].set_visible(False)
    ax.tick_params(labelsize=7)
    ax.title.set_size(9)
    ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
fig.supxlabel('mm10 chr12 coordinate minus 109,460,000 (bases)',fontsize=8)
for ext in ['pdf','svg']:fig.savefig(root/f'fetal_paired_figure.{ext}',bbox_inches='tight')
