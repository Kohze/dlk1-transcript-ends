"""Compare the local methylation profile at the two brain C declines with held-out tissues."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--archive',type=Path)
archive=p.parse_args().archive
path=root/'fetal_region_cpg_specimens.tsv.gz'
if archive:
    d=pd.read_table(archive/'dlk1_cpg_calls.tsv.gz')
    d[['reference_C','island','biosample','tissue','age','depth','methylation']].to_csv(path,sep='\t',index=False)
d=pd.concat([pd.read_table(path),pd.read_table(root/'dlk1_E145_regional_calls.tsv')],ignore_index=True)
assert not d.duplicated(['reference_C','biosample']).any()
g=d[d.depth>=5].groupby(['tissue','age','reference_C']).methylation.agg(['mean','count']).query('count==2')
stages=g['mean'].unstack()
rna=pd.read_table(root/'dlk1_expanded_fixed_intervals.tsv').set_index(['tissue','start'])
rows=[]
for t,a in rna.index:
    rows.append(stages.loc[(t,a+1)]-stages.loc[(t,a)])
changes=pd.DataFrame(rows,index=rna.index)
focal=109459771
brain=changes.loc[[('midbrain',12.5),('hindbrain',15.5)]]
scores=[]
for idx,delta in changes.iterrows():
    valid=delta.dropna().index.intersection(brain.dropna(axis=1).columns)
    record=dict(tissue=idx[0],start=idx[1],sites=len(valid),rna=rna.loc[idx,'rna'],depth=rna.loc[idx,'depth'])
    for name,ids in [('all',valid),('exclude_focal',valid.drop(focal,errors='ignore'))]:
        a=brain[ids].to_numpy()
        target=delta[ids].to_numpy()
        # Positive cosine indicates a profile resembling the two reference C-loss intervals.
        unit=a/np.linalg.norm(a,axis=1,keepdims=True)
        reference=unit.mean(axis=0)
        record[name]=target@reference/(np.linalg.norm(target)*np.linalg.norm(reference))
    scores.append(record)
out=pd.DataFrame(scores)
out.to_csv(root/'fetal_region_cpg_similarity.tsv',sep='\t',index=False)
triplet=changes.loc[[('midbrain',12.5),('hindbrain',15.5),('heart',12.5)]].T
triplet.columns=['midbrain','hindbrain','heart']
triplet.to_csv(root/'fetal_region_cpg_focal_profiles.tsv',sep='\t')
print('Ranks',triplet.rank().loc[focal].to_dict())
print('other CpG means',triplet.drop(focal).mean().round(2).to_dict())
print('tissue correlations',triplet.drop(focal).corr().round(2))
for depth in [1,20]:
    v=out[(~out.tissue.isin(['midbrain','hindbrain']))&(out.depth>=depth)]
    for name in ['all','exclude_focal']:
        print(depth,name,len(v),'agree',sum(v[name]*v.rna<0),'Spearman',round(v[name].corr(-v.rna,method='spearman'),3))
    print(v.nlargest(3,'exclude_focal').round(3).to_string(index=False))
