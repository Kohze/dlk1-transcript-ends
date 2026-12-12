"""Compare spans in unrelated nuclear exons with equal weight per matched alignment start."""
from collections import defaultdict
import numpy as np
import pandas as pd
from fetal_paired_linkage import HERE,records

def main():
    libs=pd.read_table(HERE/'fetal_paired_manifest.tsv').query("tissue=='liver' and age==14.5").sort_values('replicate')
    refs=pd.read_table(HERE/'fetal_paired_control_reference.tsv')
    rows=[]
    for ref in refs.itertuples():
        for lib in libs.itertuples():
            groups=defaultdict(list)
            f=HERE/'fetal_paired_control_slices'/(lib.bam+'_'+ref.gene+'.bam.gz')
            for k,r in records(f,ref.chrom,ref.start,ref.end,ref.sequence):
                if r[4]:groups[k].append(r)
            for pair in groups.values():
                if len(pair)!=2:continue
                u,v=sorted(pair,key=lambda r:r[1])
                if u[0]&16 or u[1]==v[1] or (u[0]^v[0])&0xf0!=0xf0 or (u[1],u[2])!=(v[2],v[1]):continue
                # Both reads stay within one exon; all left starts allow spans of at least 500 bases.
                if u[1]<=ref.end-500:rows.append((ref.gene,lib.bam,u[1],v[3]-u[1]))
    spans=pd.DataFrame(rows,columns=['gene','bam','left','span'])
    hist=spans.value_counts().rename('n').reset_index().sort_values(['gene','bam','left','span'])
    hist.to_csv(HERE/'fetal_paired_control_spans.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    summary=[];curves=[]
    for gene,g in spans.groupby('gene'):
        counts=g.groupby(['left','bam']).size().unstack().fillna(0)
        for minimum in [1,3,5]:
            starts=counts.index[counts.min(axis=1)>=minimum]
            for bam,d in g[g.left.isin(starts)].groupby('bam'):
                w=1/d.groupby('left').span.transform('size')/len(starts)
                assert np.isclose(w.sum(),1)
                summary.append(dict(gene=gene,minimum=minimum,bam=bam,starts=len(starts),pairs=len(d),mean_span=sum(w*d.span),fraction_300=w[d.span>=300].sum(),fraction_350=w[d.span>=350].sum(),fraction_500=w[d.span>=500].sum()))
                if minimum==1:
                    for length in range(100,551):
                        curves.append(dict(gene=gene,bam=bam,length=length,fraction=w[d.span>=length].sum()))
    out=pd.DataFrame(summary)
    out.to_csv(HERE/'fetal_paired_control_comparison.tsv',sep='\t',index=False)
    pd.DataFrame(curves).to_csv(HERE/'fetal_paired_control_survival.tsv',sep='\t',index=False)
    print(out.round(3).to_string(index=False))
if __name__=='__main__':main()
