"""Audit the fixed brain-nominated Dlk1 CpG in other tissues and matched biosamples."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
path=root/'fetal_fixed_cpg_specimens.tsv'
if archive:
    reads=pd.read_table(archive/'dlk1_encode_junctions.tsv.gz').query('intron_start1==109459893')
    reads['C']=reads.reads.where(reads.intron_end1.eq(109460111),0)
    r=reads.groupby(['biosample','tissue','age'],as_index=False)[['reads','C']].sum()
    c=pd.read_table(archive/'dlk1_cpg_calls.tsv.gz').query('reference_C==109459771')
    m=c.merge(r,how='outer',on=['biosample','tissue','age'],validate='one_to_one')
    assert m.reads.count()==len(r) and m.methylation.count()==len(c)
    m.to_csv(path,sep='\t',index=False)
m=pd.read_table(path)
m['usage']=100*m.C/m.reads
brain=['midbrain','hindbrain']
stages=[]
for (tissue,age),g in m.groupby(['tissue','age']):
    assert g.methylation.count()==g.usage.count()==2
    g=g.sort_values('methylation')
    paired=g.dropna(subset=['usage','methylation'])
    stages.append(dict(tissue=tissue,age=age,cpg=g.methylation.mean(),rna=g.usage.mean(),depth=g.reads.min(),
                       wgbs=g.depth.min(),flagged=g.flagged.any(),cpg_gap=paired.methylation.diff().iloc[-1] if len(paired)==2 else np.nan,
                       rna_gap=paired.usage.diff().iloc[-1] if len(paired)==2 else np.nan))
s=pd.DataFrame(stages)
s.to_csv(root/'fetal_fixed_cpg_stages.tsv',sep='\t',index=False)
rows=[]
for tissue,g in s.groupby('tissue'):
    for day in g.age:
        a=g[g.age.eq(day)].iloc[0]
        b=g[g.age.eq(day+1)]
        if b.empty: continue
        b=b.iloc[0]
        rows.append(dict(tissue=tissue,start=day,cpg=b.cpg-a.cpg,rna=b.rna-a.rna,depth=min(a.depth,b.depth),
                         wgbs=min(a.wgbs,b.wgbs),flagged=a.flagged or b.flagged))
v=pd.DataFrame(rows)
v.to_csv(root/'fetal_fixed_cpg_intervals.tsv',sep='\t',index=False)
for threshold in [1,20]:
    g=v[(~v.tissue.isin(brain))&(v.depth>=threshold)]
    print(threshold,len(g),g.tissue.nunique(),(g.cpg*g.rna>0).sum(),g[['cpg','rna']].corr().iloc[0,1])
    print(g.nsmallest(3,'cpg').to_string(index=False))
    h=s[(~s.tissue.isin(brain))&(s.depth>=threshold)]
    h=h.dropna(subset=['cpg_gap','rna_gap'])
    print('matched specimens',len(h),(h.cpg_gap*h.rna_gap>0).sum(),(h.cpg_gap*h.rna_gap==0).sum())
print(v[v.tissue.isin(brain)&v.start.isin([12.5,15.5])])
if archive:
    reads=pd.read_table(archive/'dlk1_independent_junctions.tsv.gz').query('tissue=="heart" and phase=="embryo" and intron_start1==109459893').copy()
    reads['C']=reads.reads.where(reads.intron_end1.eq(109460111),0)
    reads.groupby(['external_id','unit','day'])[['C','reads']].sum().reset_index().to_csv(root/'fetal_fixed_cpg_external_heart.tsv',sep='\t',index=False)
