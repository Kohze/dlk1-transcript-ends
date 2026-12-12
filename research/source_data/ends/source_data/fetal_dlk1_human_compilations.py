"""Audit locus-wide human junctions in two Snaptron compilations against deposited RefSeq exon chains."""
from pathlib import Path
import io
import requests
import pandas as pd
root=Path(__file__).resolve().parent
a=[]
for db in ["gtexv2","srav2"]:
    url=f"https://snaptron.cs.jhu.edu/{db}/snaptron"
    r=requests.get(url,params={"regions":"chr14:100734365-100734735"},timeout=120);r.raise_for_status()
    d=pd.read_table(io.StringIO(r.text))
    d=d[(d.start.between(100734365,100734435)|d.end.isin([100734578,100734581,100734647,100734653,100734731]))&d.strand.eq("+")].copy()
    d["database"]=db
    a.append(d.drop(columns="samples"))
d=pd.concat(a);d.to_csv(root/"fetal_dlk1_human_compilations.tsv",sep="\t",index=False)
print(d[d.start.isin([100734369,100734429])&d.end.isin([100734578,100734581,100734647,100734653,100734731])][["database","start","end","samples_count","coverage_sum","annotated"]].to_string(index=False))
ref=[]
for track in ["ncbiRefSeq","knownGene"]:
    par=dict(genome="hg38",track=track,chrom="chr14",start=100734360,end=100734660)
    response=requests.get("https://api.genome.ucsc.edu/getData/track",params=par,timeout=30)
    response.raise_for_status()
    for x in response.json()[track]:
        if "exonStarts" in x:
            starts=list(map(int,x["exonStarts"].strip(",").split(",")));ends=list(map(int,x["exonEnds"].strip(",").split(",")))
        else:
            starts=[x["chromStart"]+int(v) for v in x["chromStarts"].strip(",").split(",")]
            ends=[i+int(n) for i,n in zip(starts,x["blockSizes"].strip(",").split(","))]
        for d0,a0 in zip(ends,starts[1:]):
            if 100734300<=d0<=100734700 or 100734300<=a0<=100734800:
                ref.append(dict(track=track,name=x["name"],strand=x["strand"],start=d0+1,end=a0))
p=pd.DataFrame(ref);p.to_csv(root/"fetal_dlk1_human_reference_junctions.tsv",sep="\t",index=False);print(p.to_string(index=False))
