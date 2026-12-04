"""Read the orthologous splice motifs from reciprocally mapped mammalian exon junctions."""
import gzip
from pathlib import Path
import pandas as pd
import requests
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
sites=[("D",109459832),("C",109459892),("042",109460042),("045",109460045),("111",109460111),("117",109460117),("195",109460195)]
def blocks(file,chrom,sites):
    hits={p:[] for p in sites}
    with gzip.open(file,"rt") as f:
        valid=False
        for line in f:
            if line.startswith("chain "):
                _,score,t,_,strand,lo,hi,q,sz,sg,qlo,_,_=line.split()
                valid=t==chrom and any(int(lo)<=p<int(hi) for p in sites)
                if valid: x,y=int(lo),int(qlo)
            elif valid and line.strip():
                fields=list(map(int,line.split()));n=fields[0]
                for p in sites:
                    if x<=p<x+n:
                        z=y+p-x
                        hits[p].append((q,z if sg=="+" else int(sz)-1-z,sg,int(score)))
                if len(fields)==3:x+=n+fields[1];y+=n+fields[2]
    return hits
rows=[]
for genome in ["mm10","hg38","rn5"]:
    pos=[v+i for _,v in sites for i in [-1,0]]
    if genome=="mm10": mapped={p:("chr12",p,"+") for p in pos}
    else:
        folder=(root if root.name=="source_data" else root.parent)/"reference_tables"
        fwd=blocks(folder/("mm10To"+genome.capitalize()+".over.chain.gz"),"chr12",pos)
        mapped={p:max(h,key=lambda e:e[3])[:3] for p,h in fwd.items() if h}
        for chrom in set(x[0] for x in mapped.values()):
            q=[v[1] for v in mapped.values() if v[0]==chrom]
            rev=blocks(folder/(genome+"ToMm10.over.chain.gz"),chrom,q)
            for p,(c,v,sg) in mapped.copy().items():
                if c==chrom and (not rev[v] or max(rev[v],key=lambda e:e[3])[:3]!=("chr12",p,sg)):del mapped[p]
    for label,v in sites:
        if v not in mapped or v-1 not in mapped:continue
        c,p,s=mapped[v];c2,q,s2=mapped[v-1]
        if (c,s)!=(c2,s2) or abs(p-q)!=1:continue
        b=max(p,q)
        lo,hi=b-15,b+15
        if genome=="mm10":dna=reference_sequence(c,lo,hi)
        else:
            resp=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome=genome,chrom=c,start=lo,end=hi),timeout=30)
            resp.raise_for_status();dna=resp.json()["dna"].upper()
            if s=="-":dna=dna.translate(str.maketrans("ACGT","TGCA"))[::-1]
        rows.append(dict(genome=genome,site=label,chrom=c,boundary0=b,strand=s,left=dna[:15],right=dna[15:]))
d=pd.DataFrame(rows);d.to_csv(root/"fetal_dlk1_orthologous_splice_motifs.tsv",sep="\t",index=False);print(d.to_string(index=False))

