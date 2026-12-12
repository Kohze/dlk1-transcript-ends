"""Equalize information per splice donor while preserving observed embryo identities and margins."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
meta,index,mat=study_junctions("SRP201807",allow_shared_sample=True)
events=pd.read_table(root/"fetal_embryo_donor_geometry_rank.tsv",dtype={"near":str,"far":str}).query("depth==10 and ambiguous_edges_20==0")
rng=np.random.default_rng(20261203)
replicates=20000
scores=[]
rows=[]
for event in events.itertuples():
    d={}
    for donor,position in [("d",event.donor1),("c",event.donor2)]:
        for name,acceptors in [("near",event.near),("far",event.far)]:
            keys=[(event.chrom,min(position,a),max(position,a),event.strand) for a in map(int,acceptors.split(","))]
            ix=index.get_indexer(keys)
            d[donor+name]=mat[ix[ix>=0]].sum(axis=0).A1
    frame=pd.DataFrame(d)
    frame["sample"]=meta.sample_acc.to_numpy()
    sums=frame.groupby("sample").sum()
    eligible=sums[(sums.dnear+sums.dfar>=10)&(sums.cnear+sums.cfar>=10)]
    assert len(eligible)==event.n
    observed=100*(eligible.dfar/(eligible.dfar+eligible.dnear)-eligible.cfar/(eligible.cfar+eligible.cnear))
    assert np.isclose(observed.median(),event.median_delta)
    draws=[rng.hypergeometric(eligible[k+"far"],eligible[k+"near"],10,size=(replicates,len(eligible))) for k in ["d","c"]]
    diff=10*(draws[0]-draws[1])
    score=np.median(diff,axis=1)
    scores.append(score)
    rows.append(dict(genes=event.genes,donor1=event.donor1,donor2=event.donor2,near=event.near,far=event.far,
                     embryos=len(eligible),median_observed=event.median_delta,
                     rarefied_median=np.median(score),rarefied_low=np.quantile(score,.025),
                     rarefied_high=np.quantile(score,.975),positive_fraction=(score>0).mean()))
arr=np.array(scores)
for i,row in enumerate(rows):
    strict=(arr>arr[i]).sum(axis=0)
    tied=(arr==arr[i]).sum(axis=0)
    mid=1+strict+(tied-1)/2
    row.update(first_including_ties=(strict==0).mean(),sole_first=((strict==0)&(tied==1)).mean(),
               median_midrank=np.median(mid),midrank_low=np.quantile(mid,.025),midrank_high=np.quantile(mid,.975))
res=pd.DataFrame(rows)
res.to_csv(root/"fetal_embryo_geometry_rarefaction.tsv",sep="\t",index=False)
print(res.nlargest(6,"median_observed").round(3).to_string(index=False))
