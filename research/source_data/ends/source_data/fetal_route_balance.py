"""Normalize each Dlk1 acceptor to three shared upstream junctions across prenatal brain stages."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
src=root if (root/'lead_dlk1_specimens.tsv').exists() else root.parents[2]/'output/manuscripts/Dlk1/source_data'
d=pd.read_table(root/'fetal_route_balance_counts.tsv')
sites=['up1','up2','up3']
x=d.groupby(['series','tissue','age','biosample'],as_index=False)[sites+['C','C2']].sum()
enc=pd.concat([pd.read_table(src/f) for f in ['lead_dlk1_specimens.tsv','lead_dlk1_low_depth.tsv']])
ext=pd.read_table(root/'fetal_temporal_external_counts.tsv').rename(columns={'sample_acc':'biosample'})
for series,raw in [('ENCODE',enc),('GSE100685',ext)]:
    v=x[x.series.eq(series)].set_index('biosample')[['C','C2']]
    pd.testing.assert_frame_equal(v,raw.set_index('biosample').loc[v.index,['C','C2']],check_dtype=False)
assert x[sites].min().min()>0
x['mean upstream']=x[sites].mean(axis=1)
rows=[]
for (series,tissue),v in x.groupby(['series','tissue']):
    for age in sorted(v.age.unique())[:-1]:
        a,b=[v[v.age.eq(t)] for t in (age,age+1)]
        assert len(a)==len(b)==2
        for ref in [*sites,'mean upstream']:
            for route in ['C','C2']:
                early=(a[route]/a[ref]).to_numpy()
                late=(b[route]/b[ref]).to_numpy()
                ratio=np.divide(late[:,None],early[None,:],out=np.full((2,2),np.nan),where=early[None,:]>0)
                changes=late[:,None]-early[None,:]
                rows.append(dict(series=series,tissue=tissue,start=age,reference=ref,route=route,
                                 early=early.mean(),late=late.mean(),fold=late.mean()/early.mean() if early.mean() else np.nan,
                                 min_diff=changes.min(),max_diff=changes.max(),
                                 min_fold=ratio.min(),max_fold=ratio.max(),min_depth=min((a.C+a.C2).min(),(b.C+b.C2).min())))
out=pd.DataFrame(rows)
out.to_csv(root/'fetal_route_balance_intervals.tsv',sep='\t',index=False)
print(out.query("tissue=='midbrain' and start==12.5")[['series','route','reference','fold','min_fold','max_fold']].round(3).to_string(index=False))
