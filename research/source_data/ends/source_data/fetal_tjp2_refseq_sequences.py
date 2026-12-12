"""Verify exact spliced sequence at all four Tjp2 junctions in both RefSeq records."""
from pathlib import Path
import pandas as pd
import requests

root=Path(__file__).resolve().parent
def fetch(url,params):
    r=requests.get(url,params=params,timeout=45)
    r.raise_for_status()
    return r
def dna(start,end):
    return fetch("https://api.genome.ucsc.edu/getData/sequence",dict(genome="mm10",chrom="chr19",start=start,end=end)).json()["dna"].upper()
sites={"U1":(24193830,24224850),"U2":(24138833,24224850),"T1":(24095585,24096583),"T2":(24095591,24096583)}
probes={k:(dna(a-17,a-1)+dna(b,b+16)).translate(str.maketrans("ACGT","TGCA"))[::-1] for k,(a,b) in sites.items()}
rows=[]
for accession in ["NM_001376368.1","NM_001360392.1"]:
    path=root/f"fetal_tjp2_{accession}.fa"
    if not path.exists():
        path.write_text(fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",dict(db="nuccore",id=accession,rettype="fasta",retmode="text")).text,encoding="utf8")
    header,*body=path.read_text().splitlines()
    assert header.startswith(">"+accession+" ")
    seq="".join(body)
    for label,probe in probes.items():
        assert len(probe)==32
        n=seq.count(probe)
        assert n==int(label in ["U1","T2"])
        rows.append([accession,label,probe,n,seq.find(probe)+1 if n else None])
pd.DataFrame(rows,columns="accession junction probe occurrences start_one_based".split()).to_csv(root/"fetal_tjp2_refseq_probes.tsv",sep="\t",index=False)
print(rows)
