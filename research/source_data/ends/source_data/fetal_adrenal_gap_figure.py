"""Display the sequence fit and independent evidence for each possible gap boundary."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def plot():
    data=pd.read_table(root/'fetal_adrenal_gap_boundaries.tsv.gz')
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.8),layout='constrained',sharey=False)
    for letter,ax,(route,hap) in zip('ab',axes,[('C2','CAST'),('A','B6')]):
        g=data[(data.route==route)&(data.haplotype==hap)].copy()
        p=g.pivot(index='acceptor0',columns='donor0',values='edits')
        low=p.to_numpy().min()
        x=p.columns.to_numpy()-109460000;y=p.index.to_numpy()-109462000
        im=ax.imshow(np.minimum(p.to_numpy()-low,10),extent=(x[0]-.5,x[-1]+.5,y[0]-.5,y[-1]+.5),origin='lower',aspect='equal',cmap='viridis_r',vmin=0,vmax=10)
        for mask,m,col,size in [(g.edits==low,'s','black',22),(g.motif.isin(['GTAG','GCAG','ATAC']),'o','#e6550d',19),(g.strand=='-','x','#fcfbfd',24),(g.strand=='?','+','#fcfbfd',32)]:
            v=g[mask]
            if m in ['s','o']:ax.scatter(v.donor0-109460000,v.acceptor0-109462000,marker=m,s=size,facecolors='none',edgecolors=col,lw=1)
            else:ax.scatter(v.donor0-109460000,v.acceptor0-109462000,marker=m,s=size,color=col,lw=1)
        ax.set_title(f'({letter})  {route} read, {hap} sequence',size=10,loc='left',weight='bold')
        ax.set_xlabel('Donor offset (bp)')
        ax.tick_params(labelsize=8)
    axes[0].set_ylabel('Acceptor offset (bp)')
    cb=fig.colorbar(im,ax=axes,shrink=.7,pad=.02,ticks=[0,5,10])
    cb.ax.set_yticklabels(['0','5','10+']);cb.set_label('Edits above minimum',size=8)
    labels=[('s','Minimum edits','black'),('o','Forward splice motif','#e6550d'),('x','Catalogue, reverse strand','.4'),('+','Catalogue, unknown strand','.4')]
    handles=[Line2D([],[],marker=m,markerfacecolor='none',color=c,ls='',label=l) for m,l,c in labels]
    axes[0].legend(handles=handles,loc='upper left',bbox_to_anchor=(0,-.24),ncol=2,frameon=False,fontsize=7)
    for ext in ['pdf','svg']:fig.savefig(root/f'fetal_adrenal_gap_figure.{ext}',bbox_inches='tight')
if __name__=='__main__':plot()
