"""Plot the Dlk1 donor contrast and its contribution to the four-route RNA fraction."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'fetal_donor_mixture_specimens.tsv').query('minimum==20').copy()
data['gap']=data.acceptor_D-data.acceptor_C
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.35),layout='constrained')
for label,color in [('sorted','#167477'),('Cardoso-Moreira','#a95828'),('ENCODE','#555966')]:
    g=data[data.cohort==label]
    means=g.groupby('day').gap.mean().reindex([10.5+i for i in range(8)])
    a.scatter(g.day,g.gap,color=color,s=11,alpha=.45)
    a.plot(means.index,means,color=color,marker='o',ms=3,lw=.9,label=label)
    b.scatter(g.gap,g.association_term,color=color,s=19,alpha=.8)
a.set(xlabel='Embryonic day',ylabel='D donor minus C donor (pp)',title='(a) Donor-specific contrast',xticks=[10.5,12.5,14.5,16.5])
b.set(xlabel='D donor minus C donor (pp)',ylabel='Four-route share minus C-donor share (pp)',title='(b) Four-route RNA share')
for ax in (a,b):
    ax.axhline(0,color='.55',lw=.6)
    ax.spines[['top','right']].set_visible(False)
a.legend(frameon=False,fontsize=7)
for ext in ('svg','pdf'):fig.savefig(root/('fetal_donor_mixture_figure.'+ext))
