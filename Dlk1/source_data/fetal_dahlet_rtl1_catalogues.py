"""Audit Rtl1 junction representation across mouse assemblies at uniquely lifted boundaries."""
import gzip
from pathlib import Path
import pandas as pd
import requests
root=Path(__file__).resolve().parent
r=pd.read_table(root/"fetal_dahlet_rtl1_independent_junctions.tsv")
coords=r[["acceptor1","donor1"]].drop_duplicates()
points={int(v)-1 for v in coords.to_numpy().flatten()}
chain=root.parent/"reference_tables/mm39ToMm10.over.chain.gz"
if not chain.exists():chain=root/chain.name
mapped={}
with gzip.open(chain,"rt") as f:
    active=False
    for line in f:
        v=line.split()
        if not v:continue
        if v[0]=="chain":
            active=v[2]==v[7]=="chr12" and v[4]==v[9]=="+" and int(v[10])<=max(points) and int(v[11])>min(points)
            if active:x,y=int(v[5]),int(v[10])
        elif active:
            n=int(v[0])
            for p in points:
                if y<=p<y+n:
                    assert p not in mapped
                    mapped[p]=x+p-y
            if len(v)==3:x+=n+int(v[1]);y+=n+int(v[2])
assert set(mapped)==points
results=[]
for track,assembly in [("wgEncodeGencodeCompVM39","mm39"),("ncbiRefSeq","mm39"),("ncbiRefSeq","mm10")]:
    pos=mapped if assembly=="mm39" else {p:p for p in points}
    args=dict(genome=assembly,track=track,chrom="chr12",start=min(pos.values())-500,end=max(pos.values())+500)
    response=requests.get("https://api.genome.ucsc.edu/getData/track",params=args,timeout=30)
    response.raise_for_status()
    genes=[v for v in response.json()[track] if v["name2"]=="Rtl1" and v["strand"]=="-"]
    assert genes
    for model in genes:
        starts=list(map(int,model["exonStarts"].strip(",").split(",")))
        ends=list(map(int,model["exonEnds"].strip(",").split(",")))
        joins=set(zip([v+1 for v in ends[:-1]],starts[1:]))
        for a,b in coords.itertuples(index=False,name=None):
            results.append(dict(track=track,assembly=assembly,accession=model["name"],acceptor1=a,donor1=b,
                                represented=(pos[a-1]+1,pos[b-1]+1) in joins,url=response.url))
df=pd.DataFrame(results)
df.to_csv(root/"fetal_dahlet_rtl1_catalogues.tsv",sep="\t",index=False)
print(df[df.represented].groupby(["track","assembly","acceptor1","donor1"]).size().to_string())
print(df.groupby(["track","assembly"]).accession.nunique())
