"""Rank non-Dlk1 terminal acceptor pairs without comparing route abundances."""
from pathlib import Path
from collections import defaultdict
import gzip
import re
import pandas as pd

root=Path(__file__).resolve().parent
project=root.parents[2]
gtf=root.parent/"heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz"
exons=defaultdict(list)
meta={}
with gzip.open(gtf,"rt") as f:
    for line in f:
        if line.startswith("#"):continue
        chrom,_,kind,a,b,_,strand,_,attrs=line.rstrip().split("\t")
        if kind!="exon":continue
        tags=dict(re.findall(r'(\w+) "([^"]+)"',attrs))
        tx=tags["transcript_id"]
        exons[tx].append((int(a),int(b)))
        meta[tx]=(tags["gene_id"],tags["gene_name"],chrom,strand,tags["transcript_type"])
edges=defaultdict(lambda:defaultdict(set))
for tx,chain in exons.items():
    gid,gene,chrom,strand,kind=meta[tx]
    if len(chain)<2 or gene=="Dlk1" or kind!="protein_coding":continue
    seq=sorted(chain)
    if strand=="+": donor,acc=seq[-2][1]+1,seq[-1][0]-1
    else: donor,acc=seq[1][0]-1,seq[0][1]+1
    edges[(gid,gene,chrom,strand,donor)][acc].add(tx)
rows=[]
for k,ends in edges.items():
    for a in ends:
        if a+6 in ends:
            rows.append([*k,a,a+6,",".join(sorted(ends[a])),",".join(sorted(ends[a+6]))])
t=pd.DataFrame(rows,columns="gid gene chrom strand donor low high tx_low tx_high".split())
libs=pd.read_table(root.parent/"dlk1_bam_sources.tsv")
# Rank on the minimum pooled expected fragment count across the same eight libraries.
for lib in libs.itertuples():
    path,=project.glob(f"{lib.tissue}/E{lib.age}/polyA_plus_RNA-seq/{lib.file_accession}.tsv")
    quant=pd.read_table(path,usecols=["transcript_id","expected_count"],dtype={"transcript_id":str}).set_index("transcript_id").expected_count
    t[lib.bam]=[quant.loc[(r.tx_low+","+r.tx_high).split(",")].sum() for r in t.itertuples()]
t["min_pooled_count"]=t[libs.bam].min(axis=1)
t=t.sort_values(["min_pooled_count","gid","donor","low"],ascending=[False,True,True,True])
t.to_csv(root/"fetal_six_base_candidates.tsv",sep="\t",index=False)
print(len(t),"eligible pairs;",t[["gene","chrom","strand","donor","low","high","min_pooled_count"]].head().to_string(index=False))
