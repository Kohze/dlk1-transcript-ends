"""Bound the terminal sequence reached by distinct paired-fragment coordinate configurations."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

def diverse(pairs):
    starts, i=np.unique(pairs.junction_start,return_inverse=True)
    ends, j=np.unique(pairs.end,return_inverse=True)
    graph=csr_matrix((np.ones(len(i)),(i,j)),shape=(len(starts),len(ends)))
    return int(np.sum(maximum_bipartite_matching(graph,perm_type='column')>=0))

def run(root):
    data=pd.read_table(root/'fetal_paired_fragments.tsv.gz').query('end>0')
    records=[]
    for (bam,route),g in data.groupby(['bam','route']):
        configs=g.drop_duplicates(['junction_start','end'])
        for boundary in sorted(set(configs.end)|{109460393,109460634}):
            subset=configs[configs.end>=boundary]
            records.append(dict(bam=bam,route=route,end=int(boundary),fragments=int((g.end>=boundary).sum()),configurations=len(subset),disjoint_coordinates=diverse(subset) if len(subset) else 0))
    table=pd.DataFrame(records)
    table.to_csv(root/'fetal_paired_coordinate_reach.tsv.gz',sep='\t',index=False)
    summaries=[]
    for (bam,route),g in table.groupby(['bam','route']):
        for k in [1,3,5,10,20]:
            supported=g[g.disjoint_coordinates>=k]
            if len(supported):
                summaries.append(dict(bam=bam,route=route,minimum=k,reach=int(supported.end.max())))
    out=pd.DataFrame(summaries)
    out.to_csv(root/'fetal_paired_coordinate_limits.tsv',sep='\t',index=False)
    print(out[out.bam=='ENCFF857IHR'].to_string(index=False))
    print(table[(table.bam=='ENCFF857IHR')&(table.end==109460393)].to_string(index=False))
if __name__=='__main__':run(Path(__file__).resolve().parent)
