"""Use independent exon span distributions to benchmark observable Dlk1 extensions."""
import numpy as np
import pandas as pd
from fetal_paired_linkage import HERE

def main():
    hist=pd.read_table(HERE/'fetal_paired_control_spans.tsv.gz')
    fragments=pd.read_table(HERE/'fetal_paired_fragments.tsv.gz')
    rows=[]
    for gene,g in hist.groupby('gene'):
        both=g.pivot_table(index='left',columns='bam',values='n',aggfunc='sum').dropna().index
        for bam,h in g[g.left.isin(both)].groupby('bam'):
            h=h.copy()
            h['weight']=h.n/h.groupby('left').n.transform('sum')/len(both)
            mass=h.groupby('span').weight.sum()
            survival=mass.reindex(range(max(1000,int(mass.index.max()))+1),fill_value=0).iloc[::-1].cumsum().iloc[::-1].to_numpy()
            for route,start in [('C',109460111),('C2',109460117)]:
                d=fragments.query('bam==@bam and route==@route and end>0')
                offset=109459892-d.junction_start.to_numpy()
                assert np.all((12<=offset)&(offset<=89))
                for boundary in [109460381,109460622]:
                    # A fully terminal 101-base mate can start exactly at the given route acceptor.
                    lower=offset+101
                    target=offset+boundary+12-start
                    prob=survival[target]/survival[lower]
                    rows.append(dict(control=gene,bam=bam,route=route,boundary=boundary,fragments=len(d),observed=int((d.end>=boundary+12).sum()),benchmark=prob.sum()))
    out=pd.DataFrame(rows)
    out.to_csv(HERE/'fetal_paired_reach_benchmark.tsv',sep='\t',index=False)
    print(out.round(2).to_string(index=False))
if __name__=='__main__':main()
