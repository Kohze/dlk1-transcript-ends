"""Compare the two proximal ends on three held-out read summaries."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_table(root/'fetal_M39_position_scores.tsv')
metrics = [('route_error','Junction error','Percentage points'),
           ('tv','Read-position distance','Percentage points'),
           ('logloss','Read-position log loss','Nats per read')]
fig, grid = plt.subplots(2,3,figsize=(7.1,5.8),sharey=True,layout='constrained')
axes = grid[0]
short = data[data.model=='109460381'].sort_values(['tissue','age','bam']).set_index('bam')
observed = data[data.model=='109460622'].set_index('bam').loc[short.index]
y = np.arange(len(short))
for ax,(metric,title,unit),letter in zip(axes,metrics,'abc'):
    delta = observed[metric]-short[metric]
    ax.axvline(0,color='.45',lw=.8)
    ax.axhline(3.5,color='.85',lw=.8)
    for j,value in enumerate(delta):
        color = '#146b71' if j<4 else '#97502f'
        ax.plot([0,value],[j,j],color=color,lw=1)
        ax.plot(value,j,'o',color=color,ms=4)
    ax.set_title(f'({letter}) {title}',loc='left',size=8,weight='bold')
    ax.set_xlabel(unit,fontsize=7)
    ax.tick_params(labelsize=7)
    ax.spines[['right','top']].set_visible(False)
labels=[f'{row.tissue.capitalize()}  E{row.age}  {i+1}' for i,row in zip([0,1]*4,short.itertuples())]
axes[0].set(yticks=y,yticklabels=labels,ylim=(7.6,-.6))
bins = pd.read_table(root/'fetal_boundary_classes_bins.tsv')
bins['n'] = bins.groupby(['model','bam'])['observed'].transform('sum')
for j,(start,ax,label) in enumerate(zip(sorted(bins.start.unique()),grid[1],['End at or before 381','End after 381 to 622','End beyond 622'])):
    subset = bins[bins.start==start]
    for model,key,marker,color,name in [('M39','observed','o','#202020','Observed'),('109460381','expected','|','#b35929','381 model'),('109460622','expected','x','#127376','622 model')]:
        v=subset[subset.model==model].set_index('bam').loc[short.index]
        ax.plot(100*v[key]/v.n,y,linestyle='none',marker=marker,ms=4,color=color,label=name)
    ax.axhline(3.5,color='.85',lw=.8)
    ax.set_title(f'({"def"[j]}) {label}',loc='left',size=8,weight='bold')
    ax.set_xlabel('Terminal reads (%)',fontsize=7)
    ax.tick_params(labelsize=7)
    ax.spines[['right','top']].set_visible(False)
grid[1,2].legend(frameon=False,fontsize=6,loc='lower right',bbox_to_anchor=(1,-.38),ncol=3,handlelength=.8,columnspacing=.8)
for ax in axes:
    ax.set_xlabel('622 minus 381 ('+ax.get_xlabel().lower()+')',fontsize=6.7)
for ext in ['pdf','svg']:
    fig.savefig(root/f'fetal_M39_position_figure.{ext}',bbox_inches='tight',pad_inches=.05)
