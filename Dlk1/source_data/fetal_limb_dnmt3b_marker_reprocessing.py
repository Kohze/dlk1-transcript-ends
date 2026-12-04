"""Validate the independent RRBS contrast using accession-linked raw-read WGBS reprocessing."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
import numpy as np
import pandas as pd
import requests
from pyliftover import LiftOver
root=Path(__file__).resolve().parent
mapper=LiftOver(str(root.parent/"reference_tables/mm10ToMm39.over.chain.gz"))
sites=pd.read_table(root/"fetal_limb_dnmt3b_forelimb_marker_sites.tsv")
samples=pd.read_table(root/"fetal_limb_dnmt3b_target_dna_sources.tsv")
mapped=[]
for row in sites.itertuples():
    a=mapper.convert_coordinate(row.chrom,row.start)
    b=mapper.convert_coordinate(row.chrom,row.start+1)
    if len(a)==len(b)==1 and a[0][0]==b[0][0]==row.chrom and a[0][2]==b[0][2]=="+" and b[0][1]==a[0][1]+1:
        mapped.append(dict(chrom=row.chrom,start=row.start,mm39=a[0][1],bin=row.bin,kind=row.kind))
mapped=pd.DataFrame(mapped)
tasks=[(r,chrom,g) for r in samples.itertuples() for (chrom,_),g in mapped.groupby(["chrom","bin"])]
def run(task):
    r,chrom,g=task
    span=g.mm39.to_numpy()
    track=f"SRP341070_{r.srx}_sym"
    params=dict(hubUrl="http://smithlab.usc.edu/trackdata/methylation/hub.txt",genome="mm39",track=track,chrom=chrom,start=int(span.min()),end=int(span.max())+1)
    for attempt in range(5):
        try:
            response=requests.get("https://api.genome.ucsc.edu/getData/track",params=params,timeout=45)
            response.raise_for_status()
            output=response.json()[track]
            break
        except (requests.RequestException,KeyError):
            if attempt==4:raise
            time.sleep(2**attempt)
    vals={}
    for v in output:
        for i in span[(span>=v["start"])&(span<v["end"])]:vals[i]=float(v["value"])
    return g.assign(gsm=r.gsm,reprocessed=g.mm39.map(vals))
with ThreadPoolExecutor(8) as pool:
    long=pd.concat(list(pool.map(run,tasks)),ignore_index=True)
long.to_csv(root/"fetal_limb_dnmt3b_marker_reprocessing.tsv.gz",index=False,sep="\t")
wide=long.pivot(index=["chrom","start"],columns="gsm",values="reprocessed").add_suffix("_raw")
ids=samples.gsm.tolist()
shared=sites.set_index(["chrom","start"]).join(wide).dropna(subset=ids+[i+"_raw" for i in ids])
out=shared.reset_index().groupby(["chrom","bin","kind"])[ids+[i+"_raw" for i in ids]].mean()
out["sites"]=shared.reset_index().groupby(["chrom","bin","kind"]).size()
for suffix,label in [("","deposited"),("_raw","reprocessed")]:
    wt=[r.gsm+suffix for r in samples.itertuples() if r.filename_group=="WT"]
    ko=[r.gsm+suffix for r in samples.itertuples() if r.filename_group=="KO"]
    out[label+"_separation"]=out[wt].min(axis=1)-out[ko].max(axis=1)
    out[label+"_difference"]=out[wt].mean(axis=1)-out[ko].mean(axis=1)
out.to_csv(root/"fetal_limb_dnmt3b_marker_reprocessed_windows.tsv",sep="\t")
print(out.groupby("kind").agg({"sites":["size","min","median"],"reprocessed_separation":["min","median"],"reprocessed_difference":["min","median","max"]}))
