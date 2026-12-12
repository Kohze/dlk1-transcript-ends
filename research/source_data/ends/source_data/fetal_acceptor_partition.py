"""Resolve all C-donor acceptors and partition changes in the fraction of C2 junctions."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
raw=pd.read_table(root/'fetal_donor_acceptor_run_counts.tsv.gz').query('donor==109459893')
keys=['series','tissue','age','biosample']
counts=raw.pivot_table(index=keys,columns='acceptor',values='reads',aggfunc='sum')
den=counts.sum(axis=1)
named={109460042:'B150',109460045:'B',109460111:'C',109460117:'C2'}
v=counts[list(named)].rename(columns=named)
v['remaining']=den-v.sum(axis=1)
previous=pd.read_table(root/'fetal_donor_balance_specimens.tsv').set_index(keys).loc[v.index]
assert (previous.C_donor_depth==den).all() and (previous.C_other==v.B150+v.remaining).all()
frac=v.div(den,axis=0)
frac['C_pair']=frac.C+frac.C2
frac['B_pair']=frac.B+frac.B150
frac['within_C']=frac.C2/frac.C_pair
frac.reset_index().to_csv(root/'fetal_acceptor_partition_specimens.tsv',sep='\t',index=False)
rows=[]
for (series,tissue),sub in frac.reset_index().groupby(['series','tissue']):
    for age in sorted(sub.age.unique())[:-1]:
        a,b=[sub[sub.age.eq(t)] for t in (age,age+1)]
        for early,late in product(a.itertuples(),b.itertuples()):
            within=100*(late.within_C-early.within_C)*(late.C_pair+early.C_pair)/2
            between=100*(late.C_pair-early.C_pair)*(late.within_C+early.within_C)/2
            total=100*(late.C2-early.C2)
            np.testing.assert_allclose(within+between,total,atol=1e-10)
            rows.append(dict(series=series,tissue=tissue,start=age,early=early.biosample,late=late.biosample,
                             within_C_pair=within,C_pair_weight=between,total=total,
                             **{col:100*(getattr(late,col)-getattr(early,col)) for col in ['B','B150','B_pair','remaining','C_pair']}))
d=pd.DataFrame(rows)
d.to_csv(root/'fetal_acceptor_partition_contrasts.tsv',sep='\t',index=False)
print(d.query('tissue=="midbrain" and start==12.5').groupby('series').mean(numeric_only=True).round(2).to_string())
