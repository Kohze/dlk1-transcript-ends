"""Audit two remote junctions assigned exclusively to one M21 Tjp2 model."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path
import re
import subprocess
import sys
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from dlk1_analysis import fetch_runs

runs=fetch_runs()
exons=defaultdict(list)
for line in subprocess.check_output(["rg","-F",'gene_name "Tjp2"',root.parent/"heart_reference/genes.gtf"],encoding="utf8").splitlines():
    chrom,_,feature,a,b,_,strand,_,attr=line.split("\t")
    if feature=="exon":
        assert chrom=="chr19" and strand=="-"
        exons[re.search('transcript_id "([^"]+)',attr)[1]].append((int(a),int(b)))
mapping=defaultdict(list)
for tx,chain in exons.items():
    seq=sorted(chain)
    for left,right in zip(seq,seq[1:]):mapping[(left[1]+1,right[0]-1)].append(tx)
model="ENSMUST00000232956.1"
unique=sorted(edge for edge,v in mapping.items() if v==[model])
assert unique==[(24095585,24096583),(24193830,24224850)]
def extract(edge):
    a,b=edge
    r=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params={
        "regions":f"chr19:{b}-{b}","fields":"start,end,strand,samples","sids":",".join(runs.rail_id.astype(str))},timeout=90)
    r.raise_for_status()
    data=pd.read_table(StringIO(r.text))
    out=[]
    for rec in data[(data.strand=="-")&(data.end==b)].itertuples():
        counts=dict(tuple(map(int,p.split(":"))) for p in rec.samples.strip(",").split(",") if p)
        obs=runs.assign(reads=runs.rail_id.map(counts).fillna(0).astype(int)).groupby(["file_accession","biosample","tissue","age"],as_index=False).reads.sum()
        out.append(obs.assign(start=rec.start,end=b,unique_model_edge=rec.start==a,
                              transcripts=",".join(mapping.get((rec.start,b),[]))))
    return pd.concat(out)
with ThreadPoolExecutor(2) as pool:
    edges=pd.concat(pool.map(extract,unique))
edges.to_csv(root/"fetal_tjp2_linkage_edges.tsv.gz",sep="\t",index=False)
rows=[]
for keys,g in edges.groupby(["file_accession","biosample","tissue","age","end"]):
    rows.append([*keys,g[g.unique_model_edge].reads.sum(),g.reads.sum()])
out=pd.DataFrame(rows,columns="file_accession biosample tissue age donor unique_reads donor_reads".split())
out.to_csv(root/"fetal_tjp2_linkage.tsv",sep="\t",index=False)
print(out.query("age==16.5 and tissue=='intestine'").to_string(index=False))
