"""Plot specimen-normalized Dlk1 junction counts and sensitivity to upstream reference."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
counts=pd.read_table(root/'fetal_route_balance_counts.tsv')
sites=['up1','up2','up3']
d=counts.groupby(['series','tissue','age','biosample'],as_index=False)[sites+['C','C2']].sum()
m=pd.read_table(root/'fetal_route_balance_intervals.tsv')
fig,axes=plt.subplots(3,2,figsize=(7.1,7.2),layout='constrained')
for j,route in enumerate(['C','C2']):
    a,b=axes[:2,j]
    a.axvspan(12.5,13.5,color='#eee9dd')
    b.axvline(1,color='.5',lw=.8,ls=':')
    for series,col,off in [('ENCODE','#206f72',-.09),('GSE100685','#a5522c',.09)]:
        v=d[(d.series==series)&(d.tissue=='midbrain')].copy()
        v['rate']=100*v[route]/v[sites].mean(axis=1)
        means=v.groupby('age').rate.mean()
        a.scatter(v.age+off,v.rate,color=col,s=9,alpha=.6)
        a.plot(means.index+off,means,color=col,marker='o',ms=3,lw=.9,label=series)
        v=m[(m.series==series)&(m.tissue=='midbrain')&(m.start==12.5)&(m.route==route)].set_index('reference').loc[sites+['mean upstream']]
        y=np.arange(4)+off
        b.hlines(y,v.min_fold,v.max_fold,color=col,lw=1)
        b.scatter(v.fold,y,color=col,s=16)
    a.set(xticks=np.arange(10.5,17),xlabel='Embryonic day',ylabel=route+' per 100 upstream calls')
    a.set_ylim(bottom=0)
    if j==0:a.legend(frameon=False,fontsize=7)
    b.set(yticks=np.arange(4),yticklabels=['Junction 1','Junction 2','Junction 3','Mean of three'],ylim=(3.55,-.55),xlim=(0,2.0),xlabel='E13.5 / E12.5 normalized usage')
    for ax,letter,title in [(a,'ab'[j],route+' across development'),(b,'cd'[j],route+' at the midbrain transition')]:
        ax.set_title(letter+'   '+title,loc='left',size=10,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
donor=pd.read_table(root/'fetal_donor_balance_intervals.tsv')
for ax,series,letter,color in zip(axes[2],['ENCODE','GSE100685'],['e','f'],['#206f72','#a5522c']):
    v=donor[(donor.series==series)&(donor.tissue=='midbrain')&donor.start.eq(12.5)].set_index('metric')
    partition=pd.read_table(root/'fetal_acceptor_partition_contrasts.tsv')
    four=partition[(partition.series==series)&partition.tissue.eq('midbrain')&partition.start.eq(12.5)]
    for key in ['B150','remaining']:
        v.loc[key,['change','minimum','maximum']]=[four[key].mean(),four[key].min(),four[key].max()]
    v=v.loc[['conditional_C2','C2_share','C_share','B_share','B150','remaining']]
    y=np.arange(len(v))
    ax.hlines(y,v.minimum,v.maximum,color=color,lw=1)
    ax.scatter(v.change,y,color=color,s=15)
    ax.axvline(0,color='.55',lw=.8,ls=':')
    ax.set(yticks=y,yticklabels=['C2 / (C + C2)','C2 / all','C / all','B / all','B-like 150 / all','Remaining / all'],
           ylim=(5.5,-.5),xlim=(-19,22),xlabel='E13.5 minus E12.5 share (pp)')
    ax.set_title(letter+'   '+series+' acceptor usage',loc='left',size=10,weight='bold')
    ax.tick_params(labelsize=8);ax.xaxis.label.set_size(8)
    ax.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']: fig.savefig(root/f'fetal_route_balance_figure.{ext}')
