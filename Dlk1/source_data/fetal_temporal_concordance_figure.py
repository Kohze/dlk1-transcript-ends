from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
src=root if (root/'lead_dlk1_specimens.tsv').exists() else root.parents[2]/'output/manuscripts/Dlk1/source_data'
d=pd.concat([pd.read_table(src/f) for f in ['lead_dlk1_specimens.tsv','lead_dlk1_low_depth.tsv']])
ext=pd.read_table(root/'fetal_temporal_external_counts.tsv')
ext=ext[ext.stage!='P0'].copy()
ext['age']=ext.stage.str[1:].astype(float)
r=pd.read_table(root/'fetal_temporal_concordance_intervals.tsv')
fig=plt.figure(figsize=(7.1,4.85),layout='constrained')
grid=fig.add_gridspec(2,2)
a=fig.add_subplot(grid[:,0])
for ok,style,label in [(False,'#b4b4b4','Below 20 reads'),(True,'#177477','At least 20 reads')]:
    v=r[r.min_depth.ge(20).eq(ok)]
    a.scatter(v.junction_change,v.model_change,s=19,color=style,label=label)
for t,marker in [('midbrain','s'),('hindbrain','D')]:
    v=r[r.tissue.eq(t)&r.start.eq(12.5)]
    a.scatter(v.junction_change,v.model_change,s=49,marker=marker,facecolor='none',edgecolor='black',label=t.capitalize()+' E13.5')
a.axhline(0,color='.55',lw=.8);a.axvline(0,color='.55',lw=.8)
a.set(xlabel='Junction C2 share change (pp)',ylabel='M21 C2 share change (pp)')
a.legend(frameon=False,fontsize=7)
a.set_title('a   All adjacent-stage comparisons',loc='left',size=9,weight='bold')
for i,t in enumerate(['hindbrain','midbrain']):
    ax=fig.add_subplot(grid[i,1])
    ax.axvspan(12.5,13.5,color='#eee9dd')
    for data,col,off,color,marker,label in [(d,'C2_pct_of_C_pair',-.09,'#177477','o','ENCODE junction'),(d,'rsem_C2_pct',0,'#a3502c','s','ENCODE M21'),(ext,None,.09,'#514b65','^','External junction')]:
        v=data[data.tissue.eq(t)].copy()
        v['value']=v[col] if col else 100*v.C2/(v.C2+v.C)
        ax.scatter(v.age+off,v.value,s=6,color=color,alpha=.55)
        avg=v.groupby('age').value.mean()
        ax.plot(avg.index+off,avg,color=color,marker=marker,ms=3,lw=.9,label=label)
    ax.set(ylim=(-2,102),xticks=np.arange(10.5,17),ylabel='C2 share (%)')
    ax.tick_params(labelsize=7)
    ax.set_title(('b   ' if i==0 else 'c   ')+t.capitalize(),loc='left',size=9,weight='bold')
    if i==0:ax.legend(frameon=False,fontsize=6,ncol=2,loc='center left')
    else: ax.set_xlabel('Embryonic day')
for ax in fig.axes: ax.spines[['right','top']].set_visible(False)
for extension in ['pdf','svg']: fig.savefig(root/f'fetal_temporal_concordance_figure.{extension}')
