"""Audit donor-dependent choice of two acceptor neighborhoods in the E11.5 embryo junction matrix."""
from collections import defaultdict
from pathlib import Path
from bisect import bisect_right
import sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions

def quartets(meta,idx,matrix):
    e=idx.to_frame(index=False).copy()
    e["total"]=matrix.sum(axis=1).A1
    e=e[e.strand.isin(["+","-"]) & (e.total>0)].copy()
    # Increasing oriented coordinates follow transcription on both strands.
    plus=e.strand=="+"
    e["donor"]=np.where(plus,e.start,-e.end)
    e["acc"]=np.where(plus,e.end,-e.start)
    e=e[(e.acc-e.donor).between(45,1800)]
    rows=[]
    for (chrom,strand),g in e.groupby(["chromosome","strand"],sort=False):
        if chrom not in {f"chr{i}" for i in range(1,20)}|{"chrX","chrY"}:continue
        arcs=defaultdict(dict)
        for ix,w in g.iterrows():arcs[w.donor][w.acc]=ix
        starts=sorted(arcs)
        for i,d in enumerate(starts):
            for c in starts[i+1:bisect_right(starts,d+120)]:
                if c-d<30:continue
                dc,cc=arcs[d],arcs[c]
                right=sorted(a for a in set(dc)|set(cc) if a>c)
                groups=[]
                for a in right:
                    if groups and a-groups[-1][0]<=6:groups[-1].append(a)
                    else:groups.append([a])
                eligible=[u for u in groups if any(a in dc for a in u) and any(a in cc for a in u)]
                for j,near in enumerate(eligible):
                    for far in eligible[j+1:]:
                        spacing=far[0]-near[0]
                        if spacing>140:break
                        if spacing<30 or not 65<=near[0]-c+1<=650:continue
                        values=[]
                        for lookup in [dc,cc]:
                            for accs in [near,far]:
                                indexes=[lookup[a] for a in accs if a in lookup]
                                values.append(matrix[indexes].sum(axis=0).A1)
                        # Sum technical sequencing runs within one embryo.
                        counts=pd.DataFrame(np.array(values).T,columns=["d_near","d_far","c_near","c_far"])
                        counts["sample"]=meta.sample_acc.to_numpy()
                        counts=counts.groupby("sample",as_index=False).sum()
                        dn=counts.d_near+counts.d_far
                        cn=counts.c_near+counts.c_far
                        counts["delta"]=100*(counts.d_far/dn.replace(0,np.nan)-counts.c_far/cn.replace(0,np.nan))
                        for depth in [5,10,20]:
                            ok=(dn>=depth)&(cn>=depth)
                            if ok.sum()<3:continue
                            subset=counts[ok]
                            rows.append(dict(chrom=chrom,strand=strand,donor1=abs(d),donor2=abs(c),near=",".join(str(abs(a)) for a in near),
                                             far=",".join(str(abs(a)) for a in far),donor_spacing=c-d,acceptor_spacing=spacing,
                                             shortest=near[0]-c+1,depth=depth,n=len(subset),positive=sum(subset.delta>0),
                                             negative=sum(subset.delta<0),median_delta=subset.delta.median(),
                                             **{key:subset[key].sum() for key in ["d_near","d_far","c_near","c_far"]}))
    return pd.DataFrame(rows)

if __name__=="__main__":
    meta,idx,matrix=study_junctions("SRP201807",allow_shared_sample=True)
    t=quartets(meta,idx,matrix)
    t.to_csv(root/"fetal_embryo_donor_acceptor_geometry.tsv",sep="\t",index=False)
    print(t.groupby("depth").median_delta.agg(["size","median"]).to_string())
    print(t.query("donor1==109459833 and donor2==109459893").to_string(index=False))

