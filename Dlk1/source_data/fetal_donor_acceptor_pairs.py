"""Separate acceptor choice between and within adjacent pairs at the two Dlk1 donors."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from scipy.optimize import brentq
from scipy.special import logsumexp

root=Path(__file__).resolve().parent
def source(name):
    for base in (root,root.parent,root.parents[2]/'output/manuscripts/Dlk1/source_data'):
        if (base/name).is_file():return base/name
    raise FileNotFoundError(name)

groups=[]
for cohort,name,idcol in [('ENCODE','encode','biosample'),('Cardoso-Moreira','independent','unit')]:
    raw=pd.read_table(source('dlk1_'+name+'_junctions.tsv.gz'))
    raw=raw[(raw.tissue=='liver')&(pd.to_numeric(raw.age.astype(str).str.removeprefix('E'),errors='coerce').notna())]
    edges=raw.pivot_table(index=idcol,columns=['intron_start1','intron_end1'],values='reads',aggfunc='sum',fill_value=0)
    subjects=pd.DataFrame(index=edges.index)
    for donor,start in [('D',109459833),('C',109459893)]:
        for tag,end in [('_042',109460042),('_045',109460045),('',109460111),('2',109460117)]:
            subjects[donor+tag]=edges[start,end]
    groups.append(subjects.rename_axis('sample').reset_index().assign(cohort=cohort))
sorted_counts=pd.read_table(source('fetal_sorted_liver_counts.tsv'))
groups.append(sorted_counts[sorted_counts.platform=='GPL13112'].rename(columns={'geo_accession':'sample'}).assign(cohort='sorted'))
data=pd.concat(groups,ignore_index=True)
def add_pairs(data):
    data=data.copy()
    for donor in ['C','D']:
        near=data[donor+'_042']+data[donor+'_045']
        far=data[donor]+data[donor+'2']
        data[donor+'_total']=near+far
        data[donor+'_far']=far
        data[donor+'_near']=near
        data[donor+'_pair_share']=far/(far+near)
        data[donor+'_last_share']=data[donor+'2']/far
    return data
data=add_pairs(data)
data=data[(data.D_total>=20)&(data.C_total>=20)].copy()
# At each donor, frequency of the last acceptor = P(far pair) x P(last | far pair).
data['pair_term']=100*(data.D_pair_share-data.C_pair_share)*(data.D_last_share+data.C_last_share)/2
data['within_term']=100*(data.D_last_share-data.C_last_share)*(data.D_pair_share+data.C_pair_share)/2
data['total_gap']=100*(data.D2/data.D_total-data.C2/data.C_total)
assert np.allclose(data.total_gap,data.pair_term+data.within_term)
data['pair_difference']=100*(data.D_pair_share-data.C_pair_share)
keys=['cohort','sample','C_042','C_045','C','C2','D_042','D_045','D','D2','pair_difference','pair_term','within_term','total_gap']
data[keys].to_csv(root/'fetal_donor_acceptor_pairs.tsv',sep='\t',index=False)
for cohort,g in data.groupby('cohort'):
    print(cohort,len(g),g.pair_difference.gt(0).sum(),g[['pair_difference','pair_term','within_term','total_gap']].median().round(2).to_dict(),(g.pair_term>g.within_term).sum(), 'near both >=20',((g.D_near>=20)&(g.C_near>=20)).sum())
cells=add_pairs(sorted_counts[sorted_counts.sorting=='P1 gate, DLK+'])
q=cells[(cells.D_total>0)&(cells.C_total>0)&(cells.C_far+cells.D_far>0)&(cells.C_near+cells.D_near>0)]
def conditional_result(q,label):
    null=np.array([1.])
    for c in q.itertuples():
        k=c.C_near+c.D_near
        m=c.C_total+c.D_total
        n=c.D_total
        null=np.convolve(null,hypergeom.pmf(np.arange(min(n,k)+1),m,k,n))
    x=np.arange(len(null))
    obs=q.D_near.sum()
    def distribution(logodds):
        keep=null>0
        z=np.log(null[keep])-logodds*x[keep]
        out=np.zeros_like(null)
        out[keep]=np.exp(z-logsumexp(z))
        return out
    assert np.isclose(null.sum(),1)
    point=np.exp(brentq(lambda v:distribution(v)@x-obs,-25,25))
    lo=np.exp(brentq(lambda v:distribution(v)[:obs+1].sum()-.025,-25,25))
    hi=np.exp(brentq(lambda v:distribution(v)[obs:].sum()-.025,-25,25))
    return dict(subset=label,informative=len(q),D_near=obs,expected_D_near=null@x,odds=point,lower=lo,upper=hi,p=min(1.,2*min(null[:obs+1].sum(),null[obs:].sum())))
rows=[conditional_result(q,'all')]
for stage in sorted(q['embryonic day'].unique()):
    rows.append(conditional_result(q[q['embryonic day']!=stage],'omit '+stage))
rows.append(conditional_result(q[q.D_total==1],'one D read'))
out=pd.DataFrame(rows)
out.to_csv(root/'fetal_donor_acceptor_pairs_cells.tsv',sep='\t',index=False)
print(out.round(4).to_string(index=False))
