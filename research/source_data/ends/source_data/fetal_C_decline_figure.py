from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
r=pd.read_table(root/'fetal_donor_balance_specimens.tsv')
d=pd.read_table(root/'fetal_C_decline_cpg_specimens.tsv.gz')
cal=pd.read_table(root/'fetal_C_decline_cpg_calendar.tsv')
fig,axes=plt.subplots(3,2,figsize=(7.1,7.35),layout='constrained')
for j,t in enumerate(['midbrain','hindbrain']):
    ax=axes[0,j]
    for series,col,off in [('ENCODE','#206f72',-.07),('GSE100685','#a5522c',.07)]:
        v=r[r.tissue.eq(t)&r.series.eq(series)]
        ax.scatter(v.age+off,v.C_share,s=8,color=col,alpha=.55)
        y=v.groupby('age').C_share.mean()
        ax.plot(y.index+off,y,marker='o',ms=3,color=col,lw=.9,label=series)
    start=12.5 if j==0 else 15.5
    ax.axvspan(start,start+1,color='#eae5d8',zorder=0)
    ax.set(title=('a   Midbrain' if j==0 else 'b   Hindbrain'),ylabel='C donor share (%)',ylim=(0,35),xlabel='Embryonic day',xticks=np.arange(10.5,17))
    if j==0:ax.legend(frameon=False,fontsize=7)
ax=axes[1,0]
for t,col,off in [('midbrain','#5f5488',-.07),('hindbrain','#377793',.07)]:
    v=d[d.tissue.eq(t)&d.reference_C.eq(109459771)]
    y=v.groupby('age').methylation.mean()
    ax.scatter(v.age+off,v.methylation,s=8,color=col,alpha=.55)
    ax.plot(y.index+off,y,color=col,marker='o',lw=.8,ms=3,label=t.capitalize())
    date=12.5 if t=='midbrain' else 15.5
    ax.plot([date+off,date+1+off],y.loc[[date,date+1]],color=col,lw=2.7)
ax.set(title='c   CpG at chr12:109459771',ylabel='Protected calls (%)',xlabel='Embryonic day',xticks=np.arange(10.5,17))
ax.legend(frameon=False,fontsize=7)
ax=axes[1,1]
v=cal.pivot(index='hindbrain_start',columns='midbrain_start',values='count')
ax.imshow(v,cmap='Blues',vmin=0,vmax=3,aspect='auto')
for (i,j),val in np.ndenumerate(v.to_numpy()): ax.text(j,i,str(val),ha='center',va='center',size=8)
ax.add_patch(plt.Rectangle((1.51,4.51),.98,.98,fill=False,color='#ab4f26',lw=2))
ax.set(xticks=range(6),xticklabels=v.columns+1,yticks=range(6),yticklabels=v.index+1,
       xlabel='Midbrain interval ending day',ylabel='Hindbrain interval ending day',title='d   Matching CpGs on each date pair')
extra=pd.read_table(root/'dlk1_expanded_fixed_intervals.tsv')
ax=axes[2,0]
v=extra[~extra.tissue.isin(['hindbrain','midbrain'])]
for mask,color,label in [(v.depth<20,'.65','Below 20 reads'),(v.depth>=20,'#206e74','At least 20 reads')]:
    ax.scatter(v.loc[mask,'cpg'],v.loc[mask,'rna'],color=color,s=15,label=label)
heart=v[v.tissue.eq('heart')&v.start.eq(12.5)]
ax.scatter(heart.cpg,heart.rna,facecolor='none',edgecolor='#a45030',s=53,label='Heart E12.5 to E13.5')
ax.axvline(0,color='.55',lw=.7,ls=':')
ax.axhline(0,color='.55',lw=.7,ls=':')
ax.set(xlabel='Change in CpG protection (pp)',ylabel='Change in C donor share (pp)',title='e   Ten additional tissues')
ax.legend(frameon=False,fontsize=6)
ax=axes[2,1]
v=pd.read_table(root/'dlk1_expanded_fixed_specimens.tsv').query('tissue=="heart"')
for var,col,off,label in [('methylation','#5f5488',-.07,'CpG protection'),('usage','#a5522c',.07,'C donor share')]:
    v['usage']=100*v.C/v.reads
    avg=v.groupby('age')[var].mean().reindex(np.arange(10.5,17))
    ax.scatter(v.age+off,v[var],color=col,alpha=.6,s=8)
    ax.plot(avg.index+off,avg,marker='o',ms=3,color=col,label=label)
ax.axvspan(12.5,13.5,color='#eae5d8',zorder=0)
ax.set(xlabel='Embryonic day',ylabel='Percent',xticks=np.arange(10.5,17),title='f   Heart specimens')
ax.legend(frameon=False,fontsize=6)
for ax in axes.flat:
    ax.title.set_fontsize(9);ax.title.set_weight('bold')
    ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    ax.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']:fig.savefig(root/f'fetal_C_decline_figure.{ext}')
