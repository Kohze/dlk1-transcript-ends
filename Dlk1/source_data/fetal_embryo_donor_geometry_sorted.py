"""Transfer embryo-defined donor and acceptor neighborhoods to sorted fetal-liver populations and cells."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
meta,idx,mat=study_junctions("SRP093634",allow_shared_sample=True)
sources=pd.read_table(root/"fetal_sorted_liver_counts.tsv")
m=meta[["rail_id","sample_acc"]].merge(sources,on=["rail_id","sample_acc"],validate="one_to_one")
assert m.rail_id.tolist()==meta.rail_id.tolist()
c=pd.read_table(root/"fetal_embryo_donor_geometry_rank.tsv",dtype={"near":str,"far":str}).query("depth==10")
records=[];summary=[]
for event in c.itertuples():
    z=m[["geo_accession","platform","sorting","age"]].copy()
    for prefix,v in [("d",event.donor1),("c",event.donor2)]:
        for label,ends in [("near",event.near),("far",event.far)]:
            keys=[(event.chrom,min(v,a),max(v,a),event.strand) for a in map(int,ends.split(","))]
            ii=idx.get_indexer(keys)
            z[prefix+"_"+label]=mat[ii[ii>=0]].sum(axis=0).A1
    z=z.groupby(["geo_accession","platform","sorting","age"],as_index=False,dropna=False)[["d_near","d_far","c_near","c_far"]].sum()
    z["dn"]=z.d_near+z.d_far;z["cn"]=z.c_near+z.c_far
    z["delta"]=100*(z.d_far/z.dn.replace(0,np.nan)-z.c_far/z.cn.replace(0,np.nan))
    for k in ["chrom","strand","donor1","donor2","near","far","genes","ambiguous_edges_20"]:z[k]=getattr(event,k)
    records.append(z)
    for depth in [5,10,20]:
        q=z[(z.platform=="GPL13112")&(z.dn>=depth)&(z.cn>=depth)]
        summary.append(dict(donor1=event.donor1,donor2=event.donor2,near=event.near,far=event.far,genes=event.genes,
                            ambiguous=event.ambiguous_edges_20,depth=depth,n=len(q),median_delta=q.delta.median(),
                            positive=sum(q.delta>0),negative=sum(q.delta<0),embryo_delta=event.median_delta))
s=pd.DataFrame(summary)
d=pd.concat(records)
d.to_csv(root/"fetal_embryo_donor_geometry_sorted_samples.tsv.gz",sep="\t",index=False)
s.to_csv(root/"fetal_embryo_donor_geometry_sorted_summary.tsv",sep="\t",index=False)
print(s.query("depth==10 and n>=3")[["genes","n","median_delta","positive","negative","embryo_delta","ambiguous"]].sort_values("median_delta",ascending=False).round(2).to_string(index=False))
# Verify all primary Dlk1 specimen counts against the previously extracted independent data table.
x=d.query("donor1==109459833 and donor2==109459893").set_index("geo_accession")
sums=sources.groupby("geo_accession").sum(numeric_only=True)
for old,new in [(sums.D+sums.D2,"d_far"),(sums.D_042+sums.D_045,"d_near"),(sums.C+sums.C2,"c_far"),(sums.C_042+sums.C_045,"c_near")]:
    np.testing.assert_array_equal(x[new],old.reindex(x.index))
