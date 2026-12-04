"""Compare Tjp2 splice linkage in three catalogues at exact intron boundaries."""
import gzip
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path
import pandas as pd
import requests

root=Path(__file__).resolve().parent
edges={"U1":(24193830,24224850),"U2":(24138833,24224850),
       "T1":(24095585,24096583),"T2":(24095591,24096583)}
points={p-1 for edge in edges.values() for p in edge}
mapped={}
chain=root.parent/"reference_tables/mm39ToMm10.over.chain.gz"
if not chain.exists():chain=root/chain.name
with gzip.open(chain,"rt") as stream:
    active=False
    for line in stream:
        v=line.split()
        if not v: continue
        if v[0]=="chain":
            active=v[2]==v[7]=="chr19" and v[4]==v[9]=="+" and int(v[10])<=max(points) and int(v[11])>min(points)
            if active:x,y=int(v[5]),int(v[10])
        elif active:
            n=int(v[0])
            for p in points:
                if y<=p<y+n:
                    assert p not in mapped
                    mapped[p]=x+p-y
            if len(v)==3:x+=n+int(v[1]);y+=n+int(v[2])
assert set(mapped)==points
rows=[]
for assembly,track,label in [("mm10","wgEncodeGencodeCompVM21","M21"),("mm10","ncbiRefSeq","RefSeq mm10"),("mm39","wgEncodeGencodeCompVM39","M39")]:
    path=root/f"fetal_tjp2_{track}.json"
    coords=edges if assembly=="mm10" else {k:tuple(mapped[p-1]+1 for p in edge) for k,edge in edges.items()}
    if not path.exists():
        if label=="M21":
            chains=defaultdict(list)
            for line in subprocess.check_output(["rg","-F",'gene_name "Tjp2"',root.parent/"heart_reference/genes.gtf"],encoding="utf8").splitlines():
                chrom,_,kind,a,b,_,strand,_,attr=line.split("\t")
                if kind=="exon":
                    chains[re.search('transcript_id "([^"]+)',attr)[1]].append((int(a)-1,int(b)))
            models=[dict(name=tx,name2="Tjp2",strand="-",exonStarts=",".join(str(a) for a,b in sorted(chain)),exonEnds=",".join(str(b) for a,b in sorted(chain))) for tx,chain in chains.items()]
            path.write_text(json.dumps({track:models}),encoding="utf8")
        else:
            bounds=[p for edge in coords.values() for p in edge]
            r=requests.get("https://api.genome.ucsc.edu/getData/track",params=dict(genome=assembly,track=track,chrom="chr19",start=min(bounds)-2000,end=max(bounds)+2000),timeout=45)
            r.raise_for_status()
            path.write_bytes(r.content)
    txs=[v for v in json.loads(path.read_bytes())[track] if v["name2"]=="Tjp2" and v["strand"]=="-"]
    assert txs
    for tx in txs:
        starts=list(map(int,tx["exonStarts"].strip(",").split(",")))
        ends=list(map(int,tx["exonEnds"].strip(",").split(",")))
        introns=set(zip([p+1 for p in ends[:-1]],starts[1:]))
        match=[key for key,edge in coords.items() if edge in introns]
        rows.append([label,tx["name"],",".join(match),int("U1" in match and "T2" in match)])
t=pd.DataFrame(rows,columns=["catalogue","transcript","junctions","upstream1_terminal2"])
t.to_csv(root/"fetal_tjp2_catalogues.tsv",sep="\t",index=False)
print(t.groupby(["catalogue","junctions"]).size())
print(t[t.upstream1_terminal2.eq(1)].to_string(index=False))
