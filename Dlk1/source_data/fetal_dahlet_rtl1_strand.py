"""Resolve RTL1 coverage across its two annotated exons and calibrate weak reverse signal within each library."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import numpy as np
import fsspec
import pybigtools
import requests
root=Path(__file__).resolve().parent
r=pd.read_table(root/"fetal_dahlet_embryo_domain_rna.tsv")
w=r.pivot(index=["group","gsm"],columns=["gene","strand_track"],values="coverage")
ratios=100*w.xs("Reverse",axis=1,level=1)/w.xs("Forward",axis=1,level=1)
genes=["Dlk1","Meg3","Rian","Mirg"]
qc=ratios[genes+["Rtl1"]].copy()
qc["control_max"]=ratios[genes].max(axis=1)
qc["rtl1_above_all"]=qc.Rtl1>qc.control_max
qc.to_csv(root/"fetal_dahlet_rtl1_strand_background.tsv",sep="\t")
meta=pd.read_table(root/"fetal_dahlet_embryo_sources.tsv").query("assay=='RNA-seq'")
# M21 chr12 intervals are zero-based, half-open. Rtl1 is transcribed on the minus strand.
intervals={"first_exon":(109600268,109600330),"intron":(109595488,109600268),"last_exon":(109589192,109595488),"coding":(109590171,109595403)}
url="https://api.genome.ucsc.edu/getData/track"
params=dict(genome="mm10",track="ncbiRefSeq",chrom="chr12",start=109589190,end=109610000)
ref=requests.get(url,params=params,timeout=30)
ref.raise_for_status()
models=[]
for v in ref.json()["ncbiRefSeq"]:
    if v["name2"]!="Rtl1":continue
    intervals_model=list(zip(map(int,v["exonStarts"].strip(",").split(",")),map(int,v["exonEnds"].strip(",").split(","))))
    for start,end in intervals_model:
        models.append(dict(transcript=v["name"],strand=v["strand"],start=start,end=end,url=ref.url))
        if start==109603181:intervals["predicted_internal_exon"]=(start,end)
assert intervals["predicted_internal_exon"]==(109603181,109603246)
pd.DataFrame(models).to_csv(root/"fetal_dahlet_rtl1_reference_exons.tsv",sep="\t",index=False)
def extract(row):
    rows=[]
    with fsspec.open(row.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        records=list(track.records("chr12",109589192,109603246))
        for name,(start,end) in intervals.items():
            total=sum(abs(v)*max(0,min(end,b)-max(start,a)) for a,b,v in records)
            rows.append(dict(group=row.group,gsm=row.gsm,strand=row.url.split(".")[-2],feature=name,start=start,end=end,mean_coverage=total/(end-start)))
    return rows
with ThreadPoolExecutor(8) as pool:
    counts=pd.DataFrame(v for rows in pool.map(extract,meta.itertuples()) for v in rows)
counts.to_csv(root/"fetal_dahlet_rtl1_exons.tsv",sep="\t",index=False)
print(counts.groupby(["group","strand","feature"]).mean_coverage.mean().unstack().round(4))
print(qc.groupby("group").rtl1_above_all.agg(["sum","count"]))
