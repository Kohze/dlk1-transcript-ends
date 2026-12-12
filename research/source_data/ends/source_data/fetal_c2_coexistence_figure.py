"""Compare junction fit with physical lower bounds on C2 transcript extent."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot(root):
    d=pd.read_table(root/'fetal_c2_coexistence_end_model_test.tsv')
    d[['mode','endpoint']]=d.model.str.split('_',expand=True)
    d['endpoint']=d.endpoint.astype(int)-109460000
    limits=pd.read_table(root/'fetal_paired_coordinate_limits.tsv')
    limits['offset']=limits.reach-109460000
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.1,2.95),layout='constrained')
    single=d[d['mode']=='replaced'].pivot(index='bam',columns='endpoint',values='absolute_error')
    for _,v in single.iterrows():a.plot(range(4),v,color='.78',lw=.7)
    for mode,col,marker in [('added','#236e76','o'),('replaced','#a85836','x')]:
        y=d[d['mode']==mode].groupby('endpoint').absolute_error.mean()
        a.plot(range(4),y,marker=marker,ms=5,color=col,mfc='none',lw=1,ls='-' if mode=='added' else ':',label='Long retained' if mode=='added' else 'Long removed')
    a.set(xticks=range(4),xticklabels=single.columns,xlabel='Short C2 model end (offset)',ylabel='Held-out junction error (points)')
    a.legend(frameon=False,fontsize=6)
    for route,col,m in [('C','#a85836','s'),('C2','#236e76','o')]:
        z=limits[(limits.bam=='ENCFF857IHR')&(limits.route==route)].sort_values('minimum')
        b.plot(range(len(z)),z.offset,marker=m,color=col,ms=4,lw=1,label=route)
    b.axhline(381,ls=':',color='.5',lw=.8)
    b.set(xticks=range(5),xticklabels=[1,3,5,10,20],xlabel='Required distinct start/end pairs',ylabel='Supported end (offset)')
    b.legend(fontsize=6,frameon=False)
    manifest=pd.read_table(root/'fetal_paired_manifest.tsv').sort_values(['tissue','age','replicate'])
    for j,row in enumerate(manifest.itertuples()):
        z=limits[(limits.bam==row.bam)&(limits.route=='C2')].set_index('minimum').offset
        c.plot([z[1],z[10]],[j,j],color='.65',lw=.8)
        c.scatter(z[1],j,color='white',edgecolor='#236e76',s=13)
        c.scatter(z[10],j,color='#236e76',s=13)
    c.axvline(381,ls=':',color='.5',lw=.8)
    c.set(yticks=range(len(manifest)),yticklabels=[f'{"Liver" if r.tissue=="liver" else "Brain"} {r.age:g} #{r.replicate}' for r in manifest.itertuples()],ylim=(len(manifest)-.5,-.5),xlabel='Supported C2 end (offset)')
    for ax,title in zip([a,b,c],['a   Alternative C2 catalogs','b   E14.5 liver replicate 2','c   Reach by library']):
        ax.set_title(title,loc='left',size=8,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for ext in ['pdf','svg']:fig.savefig(root/f'fetal_c2_coexistence_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':plot(Path(__file__).resolve().parent)
