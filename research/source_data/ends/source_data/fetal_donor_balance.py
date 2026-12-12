"""Compare conditional and all-acceptor shares at both Dlk1 donors."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
cols=['B','C','C2','C_other','D','D2','D_other']
x=pd.read_table(root/'fetal_route_balance_counts.tsv').groupby(['series','tissue','age','biosample'],as_index=False)[cols].sum()
x['C_donor_depth']=x[['B','C','C2','C_other']].sum(axis=1)
x['D_donor_depth']=x[['D','D2','D_other']].sum(axis=1)
for route in cols:
    total=x['D_donor_depth' if route.startswith('D') else 'C_donor_depth']
    x[route+'_share']=100*x[route]/total.where(total.gt(0))
x['conditional_C2']=100*x.C2/(x.C+x.C2)
x.to_csv(root/'fetal_donor_balance_specimens.tsv',sep='\t',index=False)
rows=[]
for (series,tissue),v in x.groupby(['series','tissue']):
    for t in sorted(v.age.unique())[:-1]:
        a,b=[v[v.age.eq(age)] for age in [t,t+1]]
        for metric in ['conditional_C2',*[c+'_share' for c in cols]]:
            if a[metric].count()!=2 or b[metric].count()!=2:continue
            delta=b[metric].to_numpy()[:,None]-a[metric].to_numpy()[None,:]
            rows.append(dict(series=series,tissue=tissue,start=t,metric=metric,early=a[metric].mean(),
                             late=b[metric].mean(),change=delta.mean(),minimum=delta.min(),maximum=delta.max()))
out=pd.DataFrame(rows)
out.to_csv(root/'fetal_donor_balance_intervals.tsv',sep='\t',index=False)
print(out.query("tissue=='midbrain' and start==12.5")[['series','metric','change','minimum','maximum']].round(2).to_string(index=False))
print(x.groupby('series').D_donor_depth.agg(['min','max',lambda v:(v>=20).sum()]))
