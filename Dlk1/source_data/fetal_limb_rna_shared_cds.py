"""Check whether limb Dlk1 abundance differences persist over shared coding bases."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from pathlib import Path
import re
import subprocess
import pandas as pd
import fsspec
import pybigtools

root=Path(__file__).resolve().parent
annotation=root/"fetal_limb_rna_shared_cds.tsv"
if not annotation.exists():
    gtf=root.parent/"heart_reference/genes.gtf"
    lines=subprocess.check_output(["rg","-F",'gene_name "Dlk1"',str(gtf)]).decode().splitlines()
    complete=set()
    cds=defaultdict(set)
    for line in lines:
        chrom,_,kind,a,b,strand_score,strand,phase,attrs=line.split("\t")
        if kind not in ("CDS","transcript"):continue
        tx=re.search(r'transcript_id "([^"]+)',attrs)[1]
        if kind=="transcript" and 'transcript_type "protein_coding"' in attrs and 'cds_start_NF' not in attrs and 'cds_end_NF' not in attrs:
            complete.add(tx)
        if kind=="CDS":cds[tx].update(range(int(a)-1,int(b)))
    common=sorted(set.intersection(*(cds[t] for t in complete)))
    assert len(complete)==7 and common
    blocks=[]
    for _,run in groupby(enumerate(common),key=lambda v:v[1]-v[0]):
        sites=[v for i,v in run]
        blocks.append(dict(start=sites[0],end=sites[-1]+1,transcripts=",".join(sorted(complete))))
    pd.DataFrame(blocks).to_csv(annotation,sep="\t",index=False)
blocks=pd.read_table(annotation)
sources=pd.read_table(root/"fetal_limb_rna_coverage.tsv").query("gene=='Dlk1'")
def one(r):
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        regions=[]
        for w in blocks.itertuples():
            area=sum(max(0,min(w.end,end)-max(w.start,start))*v for start,end,v in track.records("chr12",w.start,w.end))
            regions.append(dict(gsm=r.gsm,genotype=r.genotype,rep=r.rep,start=w.start,end=w.end,area=area,
                                bases=w.end-w.start,mean=area/(w.end-w.start)))
    return regions
with ThreadPoolExecutor(8) as pool:
    out=pd.DataFrame([v for rows in pool.map(one,sources.itertuples()) for v in rows])
out.to_csv(root/"fetal_limb_rna_shared_cds_coverage.tsv",sep="\t",index=False)
s=out.groupby(["genotype","rep"])[["area","bases"]].sum()
s["mean"]=s.area/s.bases
print(s.round(4))
g=out.groupby(["start","end","genotype"])["mean"].mean().unstack()
print((g.deltaDNMT3B/g.wt).round(3))
print(s.loc["deltaDNMT3B","mean"].mean()/s.loc["wt","mean"].mean())
