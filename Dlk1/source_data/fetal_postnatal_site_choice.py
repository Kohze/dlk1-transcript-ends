"""Conditional endpoint test at the two most frequent processed Dlk1 termini."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import hypergeom

root = Path(__file__).resolve().parent
reads = pd.read_table(root/'fetal_postnatal_p7_reads.tsv')
assert not reads.duplicated(['gsm','read']).any()
ends = sorted(reads.query("route!='unknown'").end.value_counts().index[:2])
results = []
fig, (overview, detail) = plt.subplots(1,2,figsize=(8,3.8),layout='constrained',gridspec_kw={'width_ratios':[1,1.3]})
routes = ['A','B','B150','C','C2','D2']
colors = ['#22777b','#d98148','#a9afb2']
matrix = []
for route in routes:
    route_reads = reads.loc[reads.route==route,'end']
    counts = [(route_reads==e).sum() for e in ends]
    matrix.append(counts+[len(route_reads)-sum(counts)])
matrix = np.array(matrix)
for i,label in enumerate(['Site 1','Site 2','Other']):
    frac = matrix/matrix.sum(axis=1)[:,None]
    overview.barh(range(len(routes)),frac[:,i],left=frac[:,:i].sum(axis=1),color=colors[i],label=label)
overview.set(yticks=range(len(routes)),yticklabels=[f'{r}  ({n})' for r,n in zip(routes,matrix.sum(axis=1))],xlabel='Fraction of reads per splice route')
overview.invert_yaxis()
overview.legend(frameon=False,fontsize=8,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.14))
detail.axis('off')
comparison = reads[reads.route.isin(['C','C2']) & reads.end.isin(ends)]
display = []
for i,(gsm,g) in enumerate(reads.groupby('gsm')):
    sub = comparison.query('gsm==@gsm')
    table = pd.crosstab(sub.route,sub.end).reindex(index=['C','C2'],columns=ends,fill_value=0)
    display.append([gsm[-3:]] + [str(v) for v in table.to_numpy().flatten()])
detail.table(cellText=display,colLabels=['GSM suffix','C / 1','C / 2','C2 / 1','C2 / 2'],loc='center',cellLoc='center',edges='horizontal').scale(1,1.65)
for halo in [0,5,15,30]:
    g = reads[reads.route.isin(['C','C2'])].copy()
    g['site'] = np.select([(g.end-e).abs()<=halo for e in ends],[1,2],default=0)
    for omit in ['none', *sorted(g.gsm.unique())]:
        eligible=g[(g.site!=0) & (g.gsm!=omit)]
        dist=np.array([1.]);obs=0
        for gsm,sub in eligible.groupby('gsm'):
            n=len(sub); c=(sub.route=='C').sum(); late=(sub.site==2).sum()
            probs=hypergeom.pmf(np.arange(c+1),n,late,c)
            dist=np.convolve(dist,probs)
            obs+=((sub.route=='C') & (sub.site==2)).sum()
        p=dist[dist<=dist[obs]+1e-12].sum()
        results.append(dict(excluded_library=omit,radius_bp=halo,site1=ends[0],site2=ends[1],eligible=len(eligible),C_site2=obs,conditional_two_sided_p=p))
for ax,title in [(overview,'(a)  End use across routes'),(detail,'(b)  C and C2 reads by library')]:
    ax.set_title(title,loc='left',size=10,weight='bold')
overview.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']:
    fig.savefig(root/f'fetal_postnatal_site_choice_figure.{ext}')
pd.DataFrame(results).to_csv(root/'fetal_postnatal_site_choice_test.tsv',sep='\t',index=False)
print(pd.DataFrame(results))
