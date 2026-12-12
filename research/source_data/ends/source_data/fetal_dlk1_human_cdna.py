"""Seek independently deposited cDNAs supporting the three human C-donor junctions."""
from pathlib import Path
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
def get(track):
    res=requests.get("https://api.genome.ucsc.edu/getData/track",params=dict(genome="hg38",track=track,chrom="chr14",start=100734360,end=100734740),timeout=45)
    res.raise_for_status();return res.json()[track]
ret=[]
for track in ["mrna","est"]:
    for r in get(track):
        starts=list(map(int,r["tStarts"].strip(",").split(",")))
        sizes=list(map(int,r["blockSizes"].strip(",").split(",")))
        for i,(l,rr) in enumerate(zip(starts,starts[1:])):
            end=l+sizes[i]
            if abs(end-100734428)<=8 and any(abs(rr-k)<=8 for k in [100734647,100734653,100734731]):
                ret.append(dict(track=track,accession=r["qName"],strand=r["strand"],donor=end,acceptor=rr,left_anchor=sizes[i],right_anchor=sizes[i+1]))
psl=pd.DataFrame(ret,columns="track accession strand donor acceptor left_anchor right_anchor".split())
psl.to_csv(root/"fetal_dlk1_human_cdna_candidates.tsv",sep="\t",index=False)
print(psl.to_string(index=False),flush=True)
seq=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="hg38",chrom="chr14",start=100734380,end=100734780),timeout=45).json()["dna"].upper()
probes={a:seq[48-15:48]+seq[a-100734380:a-100734380+15] for a in [100734647,100734653,100734731]}
def fetch(acc):
    response=requests.get(f"https://www.ebi.ac.uk/ena/browser/api/fasta/{acc}",timeout=45)
    response.raise_for_status();assert response.text.startswith(">")
    q="".join(response.text.splitlines()[1:]).upper()
    return [dict(accession=acc,acceptor=a,exact=w in q or w.translate(str.maketrans("ACGT","TGCA"))[::-1] in q) for a,w in probes.items()]
with ThreadPoolExecutor(5) as pool:
    out=pd.DataFrame([r for g in pool.map(fetch,psl.accession.unique()) for r in g],columns=["accession","acceptor","exact"])
out.to_csv(root/"fetal_dlk1_human_cdna_verified.tsv",sep="\t",index=False);print(out[out.exact].to_string(index=False))
