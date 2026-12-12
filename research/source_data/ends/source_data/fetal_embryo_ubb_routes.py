"""Audit the dominant Ubb donor routes against the tandem-coding sequence and read lengths."""
from pathlib import Path
import sys
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
from sorted_cortex_splicing import study_junctions

edges=[(d,a) for d in [62552597,62552650] for a in [62552822,62552824,62552877,62552883]]
meta,idx,mat=study_junctions("SRP201807",allow_shared_sample=True)
rows=[]
for d,a in edges:
    ix=idx.get_indexer([("chr11",d,a,"+")])[0]
    n=int(mat[ix].sum()) if ix>=0 else 0
    rows.append(dict(donor1=d,acceptor1=a,gap=a-d+1,reads=n))
counts=pd.DataFrame(rows)
counts.to_csv(root/"fetal_embryo_ubb_routes.tsv",sep="\t",index=False)
print(counts.to_string(index=False))
# At every possible split of a perfect read, does the complete spliced sequence also occur
# contiguously in the Ubb locus? Test both its exact copy and its closest ungapped local copy.
seq=reference_sequence("chr11",62550000,62555000)
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
data=[]
for r in counts[counts.reads>0].itertuples():
    for length in (50,75,100,150):
        genomic=sliding_window_view(np.frombuffer(seq.encode(),dtype="S1"),length)
        for anchor in range(12,length-11):
            a=r.donor1-1-62550000;b=r.acceptor1-62550000
            word=seq[a-anchor:a]+seq[b:b+length-anchor]
            distances=(genomic!=np.frombuffer(word.encode(),dtype="S1")).sum(axis=1)
            data.append(dict(donor1=r.donor1,acceptor1=r.acceptor1,length=length,anchor=anchor,
                            closest_mismatches=distances.min(),start0=int(distances.argmin())+62550000))
out=pd.DataFrame(data)
out.to_csv(root/"fetal_embryo_ubb_read_specificity.tsv.gz",sep="\t",index=False)
print(out.query("length==100").groupby(["donor1","acceptor1"]).closest_mismatches.agg(["min","median","max"]).to_string())
