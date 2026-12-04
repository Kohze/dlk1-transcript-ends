"""Compare acceptor-adjacent co-protection to nearby CpG pairs on the same WGBS libraries."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import fragment_calls, RemoteBam
from contextlib import closing

sources=pd.read_table(root/"fetal_pair_cpg_fragment_sources.tsv")
sites=sorted(pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz").reference_C.unique())
pairs=[(int(a),int(b)) for a,b in combinations(sites,2) if 50<=b-a<=70]
focal=(109460047,109460107)
def one(row):
    path=root/"dlk1_wgbs_slices"/(row.bam+".bam")
    if path.exists():
        blob=path.read_bytes()
    else:
        remote=RemoteBam(row.url,row.size)
        with closing(remote.session):
            blob=remote.slice("chr12",min(sites)-1,max(sites)+2)
    calls=fragment_calls(blob,"chr12",sites,by_strand=True)
    records=[]
    for a,b in pairs:
        for strand in ("C","G"):
            states=[2*m[a]+m[b] for s,m in calls if s==strand and a in m and b in m]
            counts=np.bincount(states,minlength=4) if states else np.zeros(4,dtype=int)
            records.append([row.biosample,strand,a,b,*counts])
    return records
with ThreadPoolExecutor(4) as pool:
    records=[v for specimen in pool.map(one,sources.itertuples()) for v in specimen]
detail=pd.DataFrame(records,columns=["biosample","strand","a","b","n00","n01","n10","n11"])
detail.to_csv(root/"fetal_pair_cpg_local_counts.tsv",sep="\t",index=False)
rows=[]
for (a,b),g in detail.groupby(["a","b"]):
    depth=g[["n00","n01","n10","n11"]].sum(axis=1)
    g=g.loc[depth>0]
    depth=depth.loc[g.index]
    near=g.n10+g.n11
    far=g.n01+g.n11
    expected=near*far/depth
    residual=g.n11-expected
    # Excess over independence and fraction of the maximum positive excess
    # given the two observed margins in each specimen and strand.
    maximum=(np.minimum(near,far)-expected).sum()
    rows.append(dict(a=a,b=b,distance=b-a,depth=depth.sum(),observed=g.n11.sum(),
                     expected=expected.sum(),excess_pp=100*residual.sum()/depth.sum(),
                     fraction_max=residual.sum()/maximum if maximum else np.nan))
out=pd.DataFrame(rows)
out.to_csv(root/"fetal_pair_cpg_local_controls.tsv",sep="\t",index=False)
f=out[(out.a==focal[0])&(out.b==focal[1])].iloc[0]
assert f.depth==212 and f.observed==55
controls=out[~out.a.isin(focal)&~out.b.isin(focal)]
print("focal",f.to_dict())
for low,high in [(50,70),(55,65),(60,60)]:
    c=controls[controls.distance.between(low,high)]
    print(low,high,len(c),c[["depth","excess_pp","fraction_max"]].median().to_dict(),
          (c.excess_pp>f.excess_pp).sum(),(c.fraction_max>f.fraction_max).sum(),(c.excess_pp>0).sum())
