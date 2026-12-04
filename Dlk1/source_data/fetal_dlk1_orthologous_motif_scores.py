"""Score actual orthologous donor and acceptor sequence using published MaxEntScan tables."""
from pathlib import Path
import math
import requests
import pandas as pd
import sys
import hashlib
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
sites=pd.read_table(root/"fetal_dlk1_orthologous_splice_motifs.tsv",dtype={"site":str})
def get(url,**kwargs):
    r=requests.get(url,timeout=45,**kwargs);r.raise_for_status();return r
commit="b5e69aadd745fcd9ee65c9dd0ff21b902a63a825"
prefix=f"https://raw.githubusercontent.com/kepbod/maxentpy/{commit}/maxentpy/data/"
d5=get(prefix+"score5_matrix.txt").content;d3=get(prefix+"score3_matrix.txt").content
m5={k:float(v) for k,v in (line.split() for line in d5.decode().splitlines())}
m3={(int(i),int(k)):float(v) for i,k,v in (line.split() for line in d3.decode().splitlines())}
def score5(seq):
    assert seq[3:5]=="GT"
    return math.log2(.9896*.9884/(.23*.27)*m5[seq[:3]+seq[5:]])
def score3(seq):
    assert seq[18:20]=="AG"
    s=seq[:18]+seq[20:]
    vals=[]
    for i,(l,r) in enumerate([(0,7),(7,14),(14,21),(4,11),(11,18),(4,7),(7,11),(11,14),(14,18)]):
        idx=0
        for n in s[l:r]:idx=4*idx+"ACGT".index(n)
        vals.append(math.log2(m3[i,idx]))
    return math.log2(.9903*.9905/(.27*.23))+sum(vals[:5])-sum(vals[5:])
assert round(score5("CAGGTAAGT"),2)==10.86 and round(score3("TTCCAAACGAACTTTTGTAGGGA"),2)==2.89
out=[]
for x in sites.itertuples():
    isdonor=x.site in ["D","C"]
    if isdonor:seq=x.left[-3:]+x.right[:6]
    else:
        assert x.strand=="+"
        if x.genome=="mm10":seq=reference_sequence(x.chrom,x.boundary0-20,x.boundary0+3)
        else:seq=get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome=x.genome,chrom=x.chrom,start=x.boundary0-20,end=x.boundary0+3)).json()["dna"].upper()
    out.append(dict(genome=x.genome,site=x.site,sequence=seq,score=(score5 if isdonor else score3)(seq),matrix_commit=commit,matrix_sha256=hashlib.sha256(d5 if isdonor else d3).hexdigest()))
df=pd.DataFrame(out);df.to_csv(root/"fetal_dlk1_orthologous_motif_scores.tsv",sep="\t",index=False);print(df.pivot(index="site",columns="genome",values="score").round(2))

