"""Freeze RRBS marker and control windows in the independent E11.5 cohort before querying forelimb WGBS."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io
import requests
import pandas as pd
import numpy as np
import fsspec
import pybigtools
root=Path(__file__).resolve().parent
src=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").drop_duplicates("gsm")
early=src.query("study=='GSE60334'").sort_values("gsm")
late=src.query("study=='GSE185765'").sort_values("gsm")
chrs=["chr"+str(i) for i in range(1,20) if i not in (2,8,12)]
def get_rrbs(row):
    r=requests.get(row.url,timeout=100)
    r.raise_for_status()
    df=pd.read_table(io.BytesIO(r.content),compression="gzip",header=None,comment="#",names=["chrom","start","end","feature","v"],low_memory=False)
    df=df[df.chrom.isin(chrs)&df.feature.eq("CG")].copy()
    df.start=pd.to_numeric(df.start)
    df.v=pd.to_numeric(df.v)
    assert df.v.between(0,1).all()
    return df.set_index(["chrom","start"]).v.rename(row.gsm)
with ThreadPoolExecutor(4) as pool:
    sites=pd.concat(list(pool.map(get_rrbs,early.itertuples())),axis=1,join="inner").reset_index()
sites["bin"]=sites.start//1000
wt=early[~early.title.str.contains("3BKO")].gsm.tolist()
ko=early[early.title.str.contains("3BKO")].gsm.tolist()
grouped=sites.groupby(["chrom","bin"])
means=grouped[wt+ko].mean()
means["n"]=grouped.size()
means["gap"]=means[wt].min(axis=1)-means[ko].max(axis=1)
means["baseline"]=means[wt].mean(axis=1)
means["range"]=means[wt+ko].max(axis=1)-means[wt+ko].min(axis=1)
means=means.query("n>=5").reset_index()
picks=[]
for chrom in chrs:
    frame=means[means.chrom==chrom]
    marker=frame.sort_values(["gap","n","bin"],ascending=[False,False,True]).iloc[0]
    control=frame[(frame.range<=.1)&(abs(frame.bin-marker.bin)>=100)&(frame.n.between(marker.n/2,marker.n*2))].copy()
    control["distance"]=abs(control.baseline-marker.baseline)
    control=control.sort_values(["distance","bin"]).iloc[0]
    picks.extend([dict(chrom=chrom,bin=r.bin,kind=k,auclair_min_gap=r.gap) for k,r in [("marker",marker),("control",control)]])
freeze=sites.merge(pd.DataFrame(picks),on=["chrom","bin"],validate="many_to_one")
freeze.to_csv(root/"fetal_limb_dnmt3b_frozen_rrbs_markers.tsv",sep="\t",index=False)
def read_bw(row):
    result=[]
    with fsspec.open(row.url,"rb",block_size=131072).open() as remote, pybigtools.open(remote) as track:
        for (chrom,b),g in freeze.groupby(["chrom","bin"]):
            pos=set(g.start)
            for x,y,v in track.records(chrom,int(b*1000),int((b+1)*1000)):
                if x in pos:result.append((chrom,x,v))
    return pd.DataFrame(result,columns=["chrom","start",row.gsm]).set_index(["chrom","start"])[row.gsm]
with ThreadPoolExecutor(4) as pool:
    allsites=freeze.set_index(["chrom","start"]).join(pd.concat(list(pool.map(read_bw,late.itertuples())),axis=1),how="left")
allsites.to_csv(root/"fetal_limb_dnmt3b_forelimb_marker_sites.tsv",sep="\t")
assayed=allsites.dropna(subset=late.gsm.tolist()).reset_index().groupby(["chrom","bin","kind"])
out=assayed[wt+ko+late.gsm.tolist()].mean()
out["sites"]=assayed.size()
out["rrbs_separation"]=out[wt].min(axis=1)-out[ko].max(axis=1)
wt2=late[~late.url.str.contains("3BKO")].gsm.tolist()
ko2=late[late.url.str.contains("3BKO")].gsm.tolist()
out["wgbs_separation"]=out[wt2].min(axis=1)-out[ko2].max(axis=1)
out["wgbs_difference"]=out[wt2].mean(axis=1)-out[ko2].mean(axis=1)
out.to_csv(root/"fetal_limb_dnmt3b_forelimb_marker_windows.tsv",sep="\t")
print(out.reset_index().groupby("kind")[["sites","rrbs_separation","wgbs_separation","wgbs_difference"]].agg(["min","median","max"]))
