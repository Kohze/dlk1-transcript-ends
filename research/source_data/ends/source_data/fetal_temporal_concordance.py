"""Compare adjacent-stage Dlk1 changes in the same tissue, using disjoint specimens for cross-assay checks."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
src=root if (root/'lead_dlk1_specimens.tsv').exists() else root.parents[2]/'output/manuscripts/Dlk1/source_data'
d=pd.concat([pd.read_table(src/f) for f in ['lead_dlk1_specimens.tsv','lead_dlk1_low_depth.tsv']],ignore_index=True)
assert d.biosample.is_unique and d.groupby(['tissue','age']).size().eq(2).all()
d['reads']=d.C+d.C2
d['junction']=100*d.C2/d.reads
d['model']=100*d.C2_TPM/(d.C_TPM+d.C2_TPM)
np.testing.assert_allclose(d.junction,d.C2_pct_of_C_pair,atol=.00001)
np.testing.assert_allclose(d.model,d.rsem_C2_pct,atol=.00001)
rows=[]
for tissue,part in d.groupby('tissue'):
    groups={age:v.sort_values('biosample') for age,v in part.groupby('age')}
    for age,early in groups.items():
        if age+1 not in groups:continue
        late=groups[age+1]
        js=late.junction.mean()-early.junction.mean()
        ms=late.model.mean()-early.model.mean()
        contrasts=[]
        for i,j in product(range(2),repeat=2):
            a=late.junction.iloc[j]-early.junction.iloc[i]
            b=late.junction.iloc[1-j]-early.junction.iloc[1-i]
            c=late.model.iloc[1-j]-early.model.iloc[1-i]
            contrasts.append([a,b,c])
        arr=np.array(contrasts)
        rows.append(dict(tissue=tissue,start=age,end=age+1,min_depth=min(late.reads.min(),early.reads.min()),
                         junction_change=js,model_change=ms,gap_change=js-ms,
                         direction_match=js*ms>0,unchanged_error=abs(js),model_error=abs(js-ms),
                         disjoint_junction_error=np.abs(arr[:,0]-arr[:,1]).mean(),
                         disjoint_model_error=np.abs(arr[:,0]-arr[:,2]).mean(),
                         individual_unchanged_error=np.abs(arr[:,0]).mean(),
                         junction_separated=(arr[:,0].min()>0 or arr[:,0].max()<0),
                         model_separated=(arr[:,2].min()>0 or arr[:,2].max()<0)))
r=pd.DataFrame(rows)
r.to_csv(root/'fetal_temporal_concordance_intervals.tsv',sep='\t',index=False)
records=[]
for panel,sub in [('all',r),('at least 20 reads',r[r.min_depth>=20])]:
    print(panel,len(sub),sub.tissue.nunique(),int(sub.direction_match.sum()),'ties',sum(sub.junction_change*sub.model_change==0))
    metrics=['model_error','unchanged_error','disjoint_junction_error','disjoint_model_error','individual_unchanged_error']
    mean=sub.groupby('tissue')[metrics].mean().mean()
    records.append(dict(panel=panel,intervals=len(sub),tissues=sub.tissue.nunique(),concordant=sub.direction_match.sum(),**mean.to_dict()))
    print(mean.round(2))
    print(sub[sub.junction_separated&sub.model_separated][['tissue','start','junction_change','model_change']].round(1).to_string(index=False))
pd.DataFrame(records).to_csv(root/'fetal_temporal_concordance_summary.tsv',sep='\t',index=False)
ext=pd.read_table(root/'fetal_temporal_external_counts.tsv')
ext=ext[ext.stage.ne('P0')].copy()
ext['age']=ext.stage.str[1:].astype(float)
ext['depth']=ext.C+ext.C2
ext['junction']=100*ext.C2/ext.depth
stats=ext.groupby(['tissue','age']).junction.agg(['mean','min','max','count'])
stats['depth']=ext.groupby(['tissue','age']).depth.min()
extrows=[]
for iv in r.itertuples():
    if (iv.tissue,iv.start) not in stats.index or (iv.tissue,iv.end) not in stats.index: continue
    a,b=stats.loc[(iv.tissue,iv.start)],stats.loc[(iv.tissue,iv.end)]
    if min(a['count'],b['count'])!=2:continue
    extrows.append(dict(tissue=iv.tissue,start=iv.start,encode_junction=iv.junction_change,encode_model=iv.model_change,
                        external=b['mean']-a['mean'],external_min=b['min']-a['max'],external_max=b['max']-a['min'],
                        min_depth=min(iv.min_depth,a.depth,b.depth)))
ev=pd.DataFrame(extrows)
ev.to_csv(root/'fetal_temporal_external_intervals.tsv',sep='\t',index=False)
for sub in [ev,ev[ev.min_depth>=20]]:
    print('External',len(sub),[(col,int((sub[col]*sub.external>0).sum())) for col in ['encode_junction','encode_model']])
print(ev[ev.start.eq(12.5)].round(2).to_string(index=False))
