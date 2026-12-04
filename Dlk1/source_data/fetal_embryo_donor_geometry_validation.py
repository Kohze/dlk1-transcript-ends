"""Annotate donor and acceptor neighborhoods and score matched geometries in a second embryo series."""
from pathlib import Path
import sys
import re
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions

calls=pd.read_table(root/"fetal_embryo_donor_acceptor_geometry.tsv",dtype={"near":str,"far":str})
ident=["chrom","strand","donor1","donor2","near","far"]
events=calls[ident].drop_duplicates().reset_index(drop=True)
events["genes"]=""
gtf=root.parent/"heart_reference/genes.gtf"
groups={chrom:g.index.to_numpy() for chrom,g in events.groupby("chrom")}
positions=events.donor1.to_numpy()
names=[[] for i in range(len(events))]
with gtf.open(encoding="utf8") as f:
    for line in f:
        if "\tgene\t" not in line:continue
        ch,_,kind,l,r,_,strand,_,att=line.split("\t")
        ii=groups.get(ch,[])
        if not len(ii):continue
        ix=ii[(positions[ii]>=int(l))&(positions[ii]<=int(r))]
        gene=re.search('gene_name "([^"]+)',att)[1]
        for j in ix:
            if events.strand.iat[j]==strand:names[j].append(gene)
events["genes"]=[",".join(sorted(set(v))) for v in names]
# E10.5 whole organism has two independently sequenced libraries. Keep discovery geometry fixed.
records=[]
for study in ["SRP022861","SRP045440","SRP201807"]:
    meta,idx,mat=study_junctions(study,allow_shared_sample=True)
    wt=meta.sample_title.str.contains("WT",case=False) if study!="SRP022861" else np.ones(len(meta),bool)
    for event in events.itertuples():
        counts=pd.DataFrame(index=meta.index)
        for donor,p in [("d",event.donor1),("c",event.donor2)]:
            for n,acceptors in [("near",event.near),("far",event.far)]:
                keys=[(event.chrom,min(p,q),max(p,q),event.strand) for q in map(int,acceptors.split(","))]
                ix=idx.get_indexer(keys)
                counts[donor+"_"+n]=mat[ix[ix>=0]].sum(axis=0).A1
        counts["sample"]=meta.sample_acc.to_numpy()
        total=counts.loc[np.asarray(wt)].groupby("sample").sum()
        for r in total.itertuples():
            records.append(dict(study=study,sample=r.Index,**{k:getattr(event,k) for k in ident},genes=event.genes,
                                d_near=r.d_near,d_far=r.d_far,c_near=r.c_near,c_far=r.c_far))
out=pd.DataFrame(records)
out.to_csv(root/"fetal_embryo_donor_geometry_validation.tsv.gz",sep="\t",index=False)
out["dn"]=out.d_near+out.d_far
out["cn"]=out.c_near+out.c_far
out["delta"]=100*(out.d_far/out.dn.replace(0,np.nan)-out.c_far/out.cn.replace(0,np.nan))
for p in [109459833,62552597,123228901,35516758]:
    print(out[out.donor1==p][["study","sample","genes","dn","cn","delta"]].round(1).to_string(index=False))
