"""Audit archive labels using the documented edited locus and reference-mapped target sequences."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io
import sys
import requests
import pandas as pd
import numpy as np
import fsspec
import pybigtools
from pyliftover import LiftOver
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
source="https://ars.els-cdn.com/content/image/1-s2.0-S009286742201128X-mmc1.xlsx"
r=requests.get(source,timeout=30)
r.raise_for_status()
table=pd.read_excel(io.BytesIO(r.content),header=None)
record=table[table.iloc[:,1]=="\u0394DNMT3B"].iloc[0]
reported=record[7].strip()
seq=reference_sequence("chr2",153640000,153700000)
targets=[]
for idx,w in enumerate(record[8].split(),1):
    hits=[]
    for strand,v in [("+",w),("-",w.translate(str.maketrans("ACGT","TGCA"))[::-1])]:
        if v in seq:
            assert seq.count(v)==1
            a=153640000+seq.index(v)
            hits.append(dict(target=idx,chrom="chr2",start=a,end=a+len(v),strand=strand,reported=reported,source=source))
    assert len(hits)==1
    targets+=hits
pd.DataFrame(targets).to_csv(root/"fetal_limb_dnmt3b_target_positions.tsv",sep="\t",index=False)
targets=sorted(targets,key=lambda r:r["start"])
left,right=targets
start,end=left["start"]-2000,right["end"]+2000
sites=[i for i in range(start,end) if seq[i-153640000:i-153640000+2]=="CG"]
lifter=LiftOver(str(root.parent/"reference_tables/mm10ToMm39.over.chain.gz"))
mapping={}
for pos in sites:
    out=lifter.convert_coordinate("chr2",pos)
    assert len(out)==1 and out[0][0]=="chr2" and out[0][2]=="+"
    mapping[out[0][1]]=pos
def region(pos):
    for w in targets:
        if w["start"]<=pos<w["end"]:return "target_"+str(w["target"])
    if left["end"]<=pos<right["start"]:return "between"
    return "flank"
samples=pd.read_table(root/"fetal_limb_dnmt3b_reprocessed.tsv").drop_duplicates("gsm")
def one(row):
    track=f"SRP341070_{row.srx}_coverage"
    params=dict(hubUrl="http://smithlab.usc.edu/trackdata/methylation/hub.txt",genome="mm39",track=track,chrom="chr2",start=min(mapping),end=max(mapping)+1)
    response=requests.get("https://api.genome.ucsc.edu/getData/track",params=params,timeout=60)
    response.raise_for_status()
    depth={}
    for v in response.json()[track]:
        for pos in range(v["start"],v["end"]):
            if pos in mapping:depth[mapping[pos]]=float(v["value"])
    with fsspec.open(row.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as bw:
        deposited={a:v for a,b,v in bw.records("chr2",start,end) if a in sites}
    return [dict(gsm=row.gsm,srx=row.srx,filename_group="KO" if "3BKO" in row.url else "WT",pos0=p,region=region(p),depth=depth.get(p,np.nan),original=deposited.get(p,np.nan)) for p in sites]
with ThreadPoolExecutor(4) as ex:out=pd.DataFrame(v for rows in ex.map(one,samples.itertuples()) for v in rows)
out.to_csv(root/"fetal_limb_dnmt3b_target_coverage.tsv",sep="\t",index=False)
print(out.groupby(["filename_group","gsm","region"]).depth.agg(["size","count","median"]).to_string())
print(out[out.region.str.startswith("target")].to_string(index=False))
