"""Compare the Dlk1 exon-end CpG against CpGs at RNA-supported donor boundaries in independent limb RRBS."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import io
import sys
import pandas as pd
import requests
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
meta,index,mat=study_junctions("SRP201807",allow_shared_sample=True)
e=index.to_frame(index=False).copy()
e["reads"]=mat.sum(axis=1).A1
e=e[(e.strand.isin(["+","-"])) & e.chromosome.isin(["chr"+str(i) for i in range(1,20)])]
e["pos"]=np.where(e.strand=="+",e.start-3,e.end)
donors=e.groupby(["chromosome","pos","strand"],as_index=False).reads.sum()
donors=donors[donors.reads>=10].rename(columns={"chromosome":"chrom"})
src=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").query("study=='GSE60334'").drop_duplicates("gsm").sort_values("gsm")
def one(row):
    r=requests.get(row.url,timeout=100)
    r.raise_for_status()
    df=pd.read_table(io.BytesIO(r.content),compression="gzip",header=None,comment="#",names=["chrom","pos","end","feature","v"],low_memory=False)
    df=df[df.chrom.isin(donors.chrom.unique())&df.feature.eq("CG")].copy()
    df.pos=pd.to_numeric(df.pos)
    df.v=pd.to_numeric(df.v)
    return df.set_index(["chrom","pos"]).v.rename(row.gsm)
with ThreadPoolExecutor(4) as pool:
    sites=pd.concat(list(pool.map(one,src.itertuples())),axis=1,join="inner").reset_index()
wt=src[~src.title.str.contains("3BKO")].gsm.tolist()
ko=src[src.title.str.contains("3BKO")].gsm.tolist()
sites["wt"]=sites[wt].mean(axis=1)
sites["ko"]=sites[ko].mean(axis=1)
sites["drop"]=sites.wt-sites.ko
sites["wt_spread"]=sites[wt].max(axis=1)-sites[wt].min(axis=1)
sites["ko_both_zero"]=sites[ko].max(axis=1)==0
focal=sites.query("chrom=='chr12' and pos==109459830").iloc[0]
bounds=sites.merge(donors,on=["chrom","pos"])
bounds.to_csv(root/"fetal_limb_donor_boundary_rrbs.tsv.gz",sep="\t",index=False)
assert len(bounds.query("chrom=='chr12' and pos==109459830 and strand=='+'"))==1
records=[]
for name,frame in [("all_assayed",sites),("RNA_supported_donor",bounds.drop_duplicates(["chrom","pos"]))]:
    for band in [.025,.05,.10]:
        select=frame[(frame.chrom!="chr12")&((frame.wt-focal.wt).abs()<=band)]
        for spread in [False,True]:
            z=select[(select.wt_spread-focal.wt_spread).abs()<=.10] if spread else select
            records.append(dict(universe=name,baseline_band=band,match_spread=spread,n=len(z),
                                median_drop=z["drop"].median(),equal_or_larger=sum(z["drop"]>=focal["drop"]-1e-10),
                                both_ko_zero=z.ko_both_zero.sum(),focal_wt=focal.wt,focal_ko=focal.ko,
                                n_chrom=z.chrom.nunique()))
summary=pd.DataFrame(records)
summary.to_csv(root/"fetal_limb_donor_boundary_rrbs_controls.tsv",sep="\t",index=False)
print(summary.round(4).to_string(index=False))
