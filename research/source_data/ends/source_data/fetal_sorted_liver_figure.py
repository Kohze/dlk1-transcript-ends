"""Evaluate shared Dlk1 acceptors in independently sorted fetal liver populations and cells."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import hypergeom
from scipy.special import logsumexp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
raw=pd.read_table(root/'fetal_sorted_liver_counts.tsv')
assert raw.geo_accession.is_unique and raw.sample_acc.is_unique
bulk=raw[raw.platform=='GPL13112'].copy()
assert len(bulk)==18 and bulk['cell marker'].eq('DLK+').all()
bulk['stage']=bulk.title.str.extract(r'E([\d.]+)#').astype(float)
bulk['C_depth']=bulk.C+bulk.C2
bulk['D_depth']=bulk.D+bulk.D2
bulk['delta_pp']=100*(bulk.D2/bulk.D_depth-bulk.C2/bulk.C_depth)
bulk['eligible']=(bulk.C_depth>=20)&(bulk.D_depth>=20)
bulk.to_csv(root/'fetal_sorted_liver_population.tsv',sep='\t',index=False)
cells=raw[raw.sorting=='P1 gate, DLK+'].copy()
assert len(cells)==251 and cells['putative cell type'].eq('hepatoblast/hepatocyte').all()
informative=cells[(cells.C+cells.C2>0)&(cells.D+cells.D2>0)&(cells.C+cells.D>0)&(cells.C2+cells.D2>0)]
null=np.array([1.])
for cell in informative.itertuples():
    n=cell.C+cell.C2+cell.D+cell.D2
    k=cell.C+cell.D
    draws=cell.D+cell.D2
    null=np.convolve(null,hypergeom.pmf(np.arange(min(k,draws)+1),n,k,draws))
assert np.isclose(null.sum(),1)
x=np.arange(len(null))
observed=informative.D.sum()
pvalue=min(1.,2*min(null[:observed+1].sum(),null[observed:].sum()))
# Tilt the common conditional distribution by the downstream-acceptor odds ratio D:C.
def probabilities(log_odds):
    valid=null>0
    weights=np.log(null[valid])-log_odds*x[valid]
    distribution=np.zeros_like(null)
    distribution[valid]=np.exp(weights-logsumexp(weights))
    return distribution
odds=np.exp(brentq(lambda v:probabilities(v)@x-observed,-20,20))
lower=np.exp(brentq(lambda v:probabilities(v)[:observed+1].sum()-.025,-20,20))
upper=np.exp(brentq(lambda v:probabilities(v)[observed:].sum()-.025,-20,20))
stat=dict(cells=len(cells),informative=len(informative),observed_D=observed,expected_D=null@x,
          odds_ratio=odds,lower=lower,upper=upper,two_sided_p=pvalue)
pd.DataFrame([stat]).to_csv(root/'fetal_sorted_liver_cell_test.tsv',sep='\t',index=False)
print(stat)
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.35),layout='constrained')
for flag,g in bulk.groupby('eligible'):
    a.scatter(g.stage+np.where(g.title.str.endswith('#1'),-.09,.09),g.delta_pp,s=32,
              facecolors='#166e74' if flag else 'white',edgecolors='#166e74',label='Depth-qualified' if flag else 'Below cutoff')
a.axhline(0,color='.45',lw=.8)
a.set(xlabel='Embryonic day',ylabel='D donor minus C donor (pp)',title='(a) Sorted populations',xticks=np.arange(10.5,19,2))
a.legend(fontsize=7,frameon=False)
compare=pd.read_table(root/'fetal_sorted_liver_cell_distributions.tsv')
np.testing.assert_allclose(null,compare['null'],atol=1e-12)
b.bar(x,null,color='#9eafb4',width=.85,label='Equal odds')
b.plot(x,compare['pooled by age'],color='#166e74',marker='o',ms=2,lw=1.3,label='Population odds by age')
b.axvline(observed,color='#a44821',label=f'Observed ({observed})')
b.set(xlim=(-.5,24),xlabel='D reads at upstream acceptor (sum)',ylabel='Conditional probability',title='(b) Within sorted cells')
b.legend(fontsize=7,frameon=False)
for ax in (a,b):ax.spines[['top','right']].set_visible(False)
for ext in ('pdf','svg'):fig.savefig(root/('fetal_sorted_liver_figure.'+ext))
