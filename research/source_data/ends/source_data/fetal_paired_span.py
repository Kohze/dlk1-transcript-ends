"""Measure nonjunction fragment spans in the Dlk1 terminal exon at matched left starts."""
from collections import defaultdict
import numpy as np
import pandas as pd
from fetal_paired_linkage import HERE, records

def main():
    rows=[]
    for lib in pd.read_table(HERE/'fetal_paired_manifest.tsv').itertuples():
        pairs=defaultdict(list)
        for key,read in records(HERE/'fetal_paired_slices'/(lib.bam+'.bam.gz')):
            if read[4]:pairs[key].append(read)
        for mates in pairs.values():
            if len(mates)!=2:continue
            u,v=sorted(mates,key=lambda x:x[1])
            if (u[0]^v[0])&0xf0!=0xf0 or (u[1],u[2])!=(v[2],v[1]):continue
            if u[0]&16 or u[1]==v[1]:continue
            rows.append((lib.bam,u[1],v[3]-u[1]))
    spans=pd.DataFrame(rows,columns=['bam','left','span'])
    hist=spans.value_counts().rename('n').reset_index().sort_values(['bam','left','span'])
    hist.to_csv(HERE/'fetal_paired_span_histogram.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    rep1,rep2='ENCFF657JSS','ENCFF857IHR'
    # Equal weight per shared start, then equal weight per pair at that start.
    out=[]
    for name,left,right in [('proximal',109460117,109460282),('between',109460382,109460523),('distal',109460623,109462623)]:
        region=spans[spans.left.between(left,right-1)&spans.bam.isin([rep1,rep2])]
        counts=region.groupby(['left','bam']).size().unstack().reindex(columns=[rep1,rep2]).fillna(0)
        for minimum in [1,3,5]:
            starts=counts.index[counts.min(axis=1)>=minimum]
            for bam in [rep1,rep2]:
                d=region[(region.bam==bam)&region.left.isin(starts)].copy()
                if d.empty:continue
                means=d.groupby('left').span.mean()
                tails=d.assign(long=d.span>=300).groupby('left').long.mean()
                out.append(dict(region=name,minimum=minimum,bam=bam,starts=len(starts),pairs=len(d),mean_span=means.mean(),fraction_300=tails.mean()))
    result=pd.DataFrame(out)
    result.to_csv(HERE/'fetal_paired_span_comparison.tsv',sep='\t',index=False)
    print(result.round(3).to_string(index=False))
if __name__=='__main__':main()
