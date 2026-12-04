"""Display phased acceptor use and sensitivity of the specimen-conditioned odds ratio."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import beta

root=Path(__file__).resolve().parent
counts=pd.read_table(root/'fetal_adrenal_haplotype_route_counts.tsv').query("rule=='archived' and phase=='both'")
meta=pd.read_table(root/'fetal_adrenal_end_manifest.tsv')
meta['age']=np.where(meta.summary.str.contains('4 days'),'P4','Adult')
meta['sex']=meta.summary.str.extract(r' (female|male) ')[0]
meta=meta.sort_values(['age','sex','accession'],ascending=[False,True,True])
estim=pd.read_table(root/'fetal_adrenal_haplotype_route_estimates.tsv').query("omit=='none'")
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig,((a,b),(c,empty))=plt.subplots(2,2,figsize=(7.1,6.35),layout='constrained',gridspec_kw={'height_ratios':[1.7,1]})
empty.remove()
for i,(hap,color,marker) in enumerate([('CAST','#116d70','o'),('B6','#a64f30','s')]):
    v=counts[counts.haplotype.eq(hap)].pivot(index='accession',columns='route',values='n').fillna(0).loc[meta.accession]
    n=v.C+v.C2
    lo=beta.ppf(.025,v.C2,n-v.C2+1)
    hi=np.where(v.C2==n,1.,beta.ppf(.975,v.C2+1,n-v.C2))
    y=np.arange(8)+(i-.5)*.24
    a.hlines(y,100*lo,100*hi,lw=.8,color=color)
    a.scatter(100*v.C2/n,y,color=color,s=15,marker=marker,label=hap)
labels=[f'{r.age}, {r.sex} ({r.accession[-3:]})' for r in meta.itertuples()]
a.set(yticks=np.arange(8),yticklabels=labels,xlabel='C2 among C and C2 reads (%)',xlim=(0,103))
a.invert_yaxis()
a.legend(loc='lower left',frameon=False,fontsize=7)
a.set_title('a   Within adrenal specimens',loc='left',fontweight='bold')
for i,(rule,color,marker,label) in enumerate([('archived','#116d70','o','Original route'),('strict','#625386','^','Strict route')]):
    v=estim[estim.rule.eq(rule)].set_index('phase').loc[['both','proximal','distal']]
    y=np.arange(3)+(i-.5)*.18
    b.hlines(y,v.lower,v.upper,color=color,lw=1)
    b.scatter(v.odds,y,color=color,marker=marker,s=20,label=label)
b.axvline(1,color='.5',lw=.8,ls=':')
b.set(yticks=range(3),yticklabels=['Both markers','CpG marker','Distal marker'],xscale='log',
      xticks=[.5,1,2],xticklabels=['0.5','1','2'],xlabel='CAST:B6 odds ratio for C2 use',ylim=(2.65,-.45))
b.minorticks_off()
b.legend(loc='lower left',frameon=False,fontsize=7)
b.set_title('b   Within-specimen odds',loc='left',fontweight='bold')
c.remove()
c=fig.add_subplot(a.get_gridspec()[1,:])
bounds=pd.read_table(root/'fetal_adrenal_missing_phase_bounds.tsv').set_index('specimen').loc[meta.accession]
for i,r in enumerate(bounds.itertuples()):
    c.vlines(i,r.lower,r.upper,color='#116d70',lw=1.7)
    c.scatter(i,r.observed,s=16,color='#116d70')
c.axhline(0,color='.55',ls=':',lw=.8)
c.set(xticks=range(8),xticklabels=[acc[-3:] for acc in meta.accession],
      ylabel='CAST minus B6 (pp)',xlabel='Specimen (accession suffix)')
c.set_title('c   Range allowed by reads of uncertain haplotype',loc='left',fontweight='bold')
for ext in ['pdf','svg']:
    fig.savefig(root/f'fetal_adrenal_haplotype_route_figure.{ext}')


