"""Freeze site and direction at the midbrain C decline and test the separate hindbrain date."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
path=root/'fetal_C_decline_cpg_specimens.tsv.gz'
if archive:
    d=pd.read_table(archive/'dlk1_cpg_calls.tsv.gz')
    d[d.tissue.isin(['midbrain','hindbrain'])].to_csv(path,sep='\t',index=False)
d=pd.read_table(path)
g=d[d.depth>=5].groupby(['reference_C','tissue','age']).methylation.agg(['mean','min','max','count']).query('count==2').reset_index()
rows=[]
for (site,tissue),v in g.groupby(['reference_C','tissue']):
    if len(v)!=7:continue
    for a,b in zip(v.sort_values('age').itertuples(),v.sort_values('age').iloc[1:].itertuples()):
        rows.append(dict(site=site,tissue=tissue,start=a.age,change=b.mean-a.mean,smallest=b.min-a.max,largest=b.max-a.min))
u=pd.DataFrame(rows)
u=u[u.groupby('site').change.transform('size')==12]
u.to_csv(root/'fetal_C_decline_cpg_intervals.tsv',sep='\t',index=False)
m=u[u.tissue.eq('midbrain')&u.start.eq(12.5)].copy()
m['rank']=m.change.abs().rank(ascending=False,method='min')
rows=[]
for r in m.itertuples():
    sign=np.sign(r.change)
    h=u[(u.site==r.site)&u.tissue.eq('hindbrain')].copy()
    h['oriented']=h.change*sign
    t=h[h.start.eq(15.5)].iloc[0]
    rows.append(dict(site=r.site,midbrain_rank=r.rank,midbrain_change=r.change,hindbrain_change=t.change,
                     hindbrain_rank=int(h.oriented.rank(ascending=False,method='min')[h.start.eq(15.5)].iloc[0]),
                     midbrain_separated=r.smallest>0 if sign>0 else r.largest<0,
                     hindbrain_separated=t.smallest>0 if sign>0 else t.largest<0))
out=pd.DataFrame(rows).sort_values('midbrain_rank')
out.to_csv(root/'fetal_C_decline_cpg_transfer.tsv',sep='\t',index=False)
print(len(out),'complete sites')
print(out.head(5).round(2).to_string(index=False))
print('same direction',sum(out.midbrain_change*out.hindbrain_change>0),'separated both',sum(out.midbrain_separated&out.hindbrain_separated))
print('nearest C acceptor',out.iloc[(out.site-109460111).abs().argsort()[:1]].to_string(index=False))
# Count site matches on every possible pair of dates to contextualize retrospective selection.
calendar=[]
for mid in sorted(u.start.unique()):
    for hind in sorted(u.start.unique()):
        peaks=[]
        for site,g in u.groupby('site'):
            for sign in [-1,1]:
                match=True
                for tissue,date in [('midbrain',mid),('hindbrain',hind)]:
                    course=g[g.tissue.eq(tissue)]
                    obs=course[course.start.eq(date)].iloc[0]
                    separated=(obs.smallest>0) if sign>0 else (obs.largest<0)
                    match &= separated and np.isclose(sign*obs.change,(sign*course.change).max())
                if match:peaks.append(str(site))
        calendar.append(dict(midbrain_start=mid,hindbrain_start=hind,count=len(peaks),sites=','.join(peaks)))
cal=pd.DataFrame(calendar)
cal.to_csv(root/'fetal_C_decline_cpg_calendar.tsv',sep='\t',index=False)
selected=cal[cal.midbrain_start.eq(12.5)&cal.hindbrain_start.eq(15.5)]
print(selected.to_string(index=False))
print(cal['count'].value_counts().sort_index())
