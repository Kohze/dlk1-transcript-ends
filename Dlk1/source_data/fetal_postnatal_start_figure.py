"""First-exon extent on individual fetal C2 sequences and reciprocal start substitutions."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
def plot(root):
    q=pd.read_table(root/'fetal_postnatal_C2_first_exon.tsv').query("file=='ENCFF684SJA'").sort_values(['first_exact0','end','read'])
    assert len(q)==9
    t=pd.read_table(root/'fetal_postnatal_M39_end_model_test.tsv')
    fig,ax=plt.subplots(1,2,figsize=(7.1,3.2),layout='constrained')
    s=ax[0]
    for j,r in enumerate(q.itertuples()):
        x=r.first_exact0-109453000
        s.hlines(j,x,726,lw=1.6,color='.77')
        s.plot(x,j,'o',color='#137579' if r.tail>=8 else '.65',ms=4)
    for x,label,col in [(308,'M39','#137579'),(654,'M21','#ad5732')]:
        s.axvline(x,color=col,ls=':',lw=1);s.text(x+.5,8.75,label,color=col,ha='left',size=7)
    s.set(yticks=[],ylim=(-.6,9.5),xlim=(290,737),xlabel='First-exon offset from chr12:109,453,000 (bp)',ylabel='Individual C2 reads')
    s.set_title('(a)   First exon on nine fetal brain C2 reads',loc='left',weight='bold',size=9)
    s=ax[1]
    for off,pair,col,label in [(-.05,['M21_C2_109460622','M21_M39_starts_C2_109460622'],'#ad5732','M21 background'),(.05,['M39_M21_starts_C2_109460622','M39_C2_109460622'],'#137579','M39 background')]:
        z=t.pivot(index='bam',columns='model',values='absolute_error')[pair]
        x=np.arange(2)+off
        for v in z.to_numpy():s.plot(x,v,color=col,lw=.6,alpha=.35)
        s.plot(x,z.mean(),marker='o',ms=3,color=col,lw=1.5,label=label)
    s.set(xticks=[0,1],xticklabels=['M21 starts','M39 starts'],ylabel='Held-out junction error (pp)',xlim=(-.28,1.28))
    s.legend(frameon=False,fontsize=7)
    s.set_title('(b)   Upstream starts and the brain C2 end',loc='left',weight='bold',size=9)
    for s in ax:s.spines[['top','right']].set_visible(False);s.tick_params(labelsize=7)
    for ext in ['pdf','svg']:fig.savefig(root/f'fetal_postnatal_start_figure.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
if __name__=='__main__':
    with plt.rc_context({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'}):plot(Path(__file__).resolve().parent)
