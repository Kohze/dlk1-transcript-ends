"""Compare independent fragment spans and transferred C/C2 reach in fetal liver."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
curves=pd.read_table(root/'fetal_paired_control_survival.tsv')
bench=pd.read_table(root/'fetal_paired_reach_benchmark.tsv').query('boundary==109460381')
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.05),layout='constrained')
colors=['#335774','#ad4a31']
for i,bam in enumerate(['ENCFF657JSS','ENCFF857IHR']):
    for gene,style in [('Actb','-'),('Pabpc1','--')]:
        u=curves[(curves.bam==bam)&(curves.gene==gene)]
        a.plot(u.length,100*u.fraction,color=colors[i],ls=style,lw=1.5,label=f'{gene}, rep {i+1}')
a.set(xlim=(100,450),ylim=(-2,102),xlabel='Aligned fragment span (bases)',ylabel='Pairs reaching span (%)',title='(a) Control fragment lengths in E14.5 liver')
a.legend(frameon=False,fontsize=7)
labels=[]
for j,(bam,route) in enumerate([(b,r) for b in ['ENCFF657JSS','ENCFF857IHR'] for r in ['C','C2']]):
    g=bench[(bench.bam==bam)&(bench.route==route)].set_index('control')
    for k,(label,metric,gene,marker,col) in enumerate([('Observed','observed','Actb','o','#252525'),('Actb estimate','benchmark','Actb','s','#14767a'),('Pabpc1 estimate','benchmark','Pabpc1','^','#c57529')]):
        b.plot(j+.17*(k-1),100*g.loc[gene,metric]/g.loc[gene,'fragments'],marker,color=col,label=label if j==0 else None,ms=5)
    labels.append(route+'\nrep '+str(1+j//2))
b.set(xlim=(-.5,3.5),ylim=(-2,62),xticks=range(4),xticklabels=labels,ylabel='Terminal mates past short end (%)',title='(b) Junction-specific reach in liver')
b.legend(frameon=False,fontsize=7,loc='upper left')
for ax in [a,b]:
    ax.spines[['right','top']].set_visible(False)
    ax.title.set_size(8.5);ax.tick_params(labelsize=7)
    ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'fetal_paired_controls_figure.{ext}',bbox_inches='tight')
