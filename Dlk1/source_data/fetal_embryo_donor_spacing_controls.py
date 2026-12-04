"""Compare the Dlk1 D-donor change with genome-wide nearby donors sharing an acceptor in the same E8.5 libraries."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
meta,idx,mat=study_junctions("SRP045440")
ko=meta.sample_title.str.contains("3BKO").to_numpy()
assert ko.sum()==3 and len(ko)==6
e=idx.to_frame(index=False).reset_index(drop=True)
e["donor"]=np.where(e.strand=="+",e.start,e.end)
e["acceptor"]=np.where(e.strand=="+",e.end,e.start)
e=e[e.strand.isin(["+","-"])]
keep=e.groupby(["chromosome","strand","acceptor"],sort=False).donor.transform("size")>1
pairs=set()
for (chrom,strand,acc),group in e[keep].groupby(["chromosome","strand","acceptor"],sort=False):
    donors=sorted(group.donor.unique(),reverse=strand=="-")
    for j,d in enumerate(donors):
        for other in donors[j+1:]:
            sep=abs(other-d)
            if sep>90:break
            if sep>=30:pairs.add((chrom,strand,d,other))
lookup=e.groupby(["chromosome","strand","donor"],sort=False).groups
v={}
def counts(key):
    if key not in v:v[key]=mat[np.asarray(lookup[key])].sum(axis=0).A1
    return v[key]
rows=[]
for chrom,strand,d,c in sorted(pairs):
    first=counts((chrom,strand,d))
    total=first+counts((chrom,strand,c))
    if total.min()<3:continue
    pooled=first.sum()/total.sum()
    if not .01<=pooled<=.5:continue
    pct=100*first/total
    rows.append(dict(chrom=chrom,strand=strand,first=d,second=c,spacing=abs(d-c),
                     pooled_pct=100*pooled,pooled_depth=total.sum(),ko_depth=total[ko].sum(),
                     wt_pct=pct[~ko].mean(),ko_pct=pct[ko].mean(),delta=pct[ko].mean()-pct[~ko].mean(),
                     zero_ko=(first[ko]==0).all(),all_wt=(first[~ko]>0).all()))
o=pd.DataFrame(rows)
o.to_csv(root/"fetal_embryo_donor_spacing_controls.tsv.gz",sep="\t",index=False)
f=o.query("chrom=='chr12' and first==109459833 and second==109459893").iloc[0]
print(f)
for tol in [0,5,30]:
    for match in [False,True]:
        g=o[(o.spacing.sub(60).abs()<=tol)&(o.chrom!="chr12")]
        if match:g=g[g.pooled_pct.between(f.pooled_pct/2,2*f.pooled_pct)&g.pooled_depth.between(f.pooled_depth/2,2*f.pooled_depth)&g.ko_depth.between(f.ko_depth/2,2*f.ko_depth)]
        print(tol,match,len(g),(g.delta<=f.delta).sum(),(g.zero_ko & g.all_wt).sum(),g.delta.median())
