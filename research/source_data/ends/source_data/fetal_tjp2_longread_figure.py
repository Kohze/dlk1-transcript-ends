"""Summarize same-read Tjp2 phasing and agreement with the deposited sequences."""
from pathlib import Path
import re
import json
import gzip
import requests
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
aligned=pd.read_table(root/"fetal_tjp2_longread_calls.tsv.gz")
raw=pd.read_table(root/"fetal_tjp2_longread_fastq.tsv.gz")
src=pd.read_table(root/"fetal_tjp2_longread_candidates.tsv")
group=src.groupby(["tissue","stage"]).reads.sum().idxmax()
use=src[(src.tissue==group[0])&(src.stage==group[1])].sort_values("biosample")
keys=["bam","biosample","read"]
assert not raw.duplicated(keys).any() and not aligned.duplicated(keys).any()
raw["raw_call"]=raw.terminal+","+raw.upstream
joint=raw.merge(aligned,on=keys,how="left",validate="one_to_one")
matched=joint[joint.junctions==joint.raw_call]
joint["probe_separation"]=(joint.t_offset0-joint.u_offset0).abs()
refseq=json.loads((root/"fetal_tjp2_ncbiRefSeq.json").read_bytes())["ncbiRefSeq"]
def between(gaps):return tuple((a,b) for a,b in gaps if a>=24095584 and b<=24224850)
refchains={}
for model in refseq:
    if model["name2"]=="Tjp2":
        ends=list(map(int,model["exonEnds"].strip(",").split(",")))
        starts=list(map(int,model["exonStarts"].strip(",").split(",")))
        refchains[model["name"]]=between(zip(ends[:-1],starts[1:]))
chainfile=root/"mm39ToMm10.over.chain.gz"
if not chainfile.exists():chainfile=root.parent/"reference_tables"/chainfile.name
segments=[]
with gzip.open(chainfile,"rt") as stream:
    active=False
    for line in stream:
        v=line.split()
        if not v:continue
        if v[0]=="chain":
            active=v[2]==v[7]=="chr19" and v[4]==v[9]=="+" and int(v[10])<=24095584 and int(v[11])>=24224850
            if active:x,y=int(v[5]),int(v[10])
        elif active:
            size=int(v[0])
            if y+size>=24094000 and y<=24227000:segments.append((x,x+size,y-x))
            if len(v)==3:x+=size+int(v[1]);y+=size+int(v[2])
def lift(base):
    mapped=[base+off for a,b,off in segments if a<=base<b]
    assert len(mapped)<=1
    return mapped[0] if mapped else None
m39={}
for model in json.loads((root/"fetal_tjp2_wgEncodeGencodeCompVM39.json").read_bytes())["wgEncodeGencodeCompVM39"]:
    if model["name2"]!="Tjp2":continue
    ends=list(map(int,model["exonEnds"].strip(",").split(",")))
    starts=list(map(int,model["exonStarts"].strip(",").split(",")))
    # Map the first and last intronic bases, then return to half-open intervals.
    mapped=[(lift(a),lift(b-1)) for a,b in zip(ends[:-1],starts[1:])]
    m39[model["name"]]=between((a,b+1) for a,b in mapped if a is not None and b is not None)
reference_path=root/"fetal_tjp2_mm10_locus.txt"
offset=24094000
if not reference_path.exists():
    response=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="mm10",chrom="chr19",start=offset,end=24226000),timeout=45)
    response.raise_for_status()
    reference_path.write_text(response.json()["dna"].upper())
ref=reference_path.read_text().strip()
assert len(ref)==24226000-offset
def intervening(r):
    if pd.isna(r.cigar):return "","",0,False
    pos=int(r.start)-1
    gaps=[]
    for n,op in re.findall(r"(\d+)([MIDNSHP=X])",r.cigar):
        n=int(n)
        if op=="N":gaps.append((pos,pos+n))
        if op in "MDN=X":pos+=n
    chain=between(gaps)
    matched_ids=",".join(k for k,v in refchains.items() if v==chain)
    # Work in reference-forward orientation and demand ordered, exact junction words.
    seq=r.sequence if r.orientation=="-" else r.sequence.translate(str.maketrans("ACGT","TGCA"))[::-1]
    cursor=0
    verified=bool(chain)
    for a,b in chain:
        word=ref[a-offset-12:a-offset]+ref[b-offset:b-offset+12]
        pos=seq.find(word,cursor)
        if pos<0:
            verified=False
            break
        cursor=pos+1
    return matched_ids,",".join(k for k,v in m39.items() if v==chain),len(chain),verified
joint[["matching_intervening_refseq","matching_intervening_m39","chain_junctions","raw_chain_verified"]]=[intervening(r) for r in joint.itertuples()]
assert set(refchains["NM_001376368.1"])-set(refchains["NM_001360392.1"])
joint.drop(columns="sequence").to_csv(root/"fetal_tjp2_longread_comparison.tsv",sep="\t",index=False)
fig,(a,b)=plt.subplots(1,2,figsize=(7.4,3.8),layout="constrained")
for i,r in enumerate(use.itertuples()):
    j=aligned[aligned.bam==r.bam].junctions.str.contains(",")
    f=joint[joint.bam==r.bam]
    same=matched[matched.bam==r.bam]
    for k,(n,label,col) in enumerate([(j.sum(),"Aligned","#737d83"),(len(f),"Original FASTQ","#ac5834"),(len(same),"Both agree","#186f71")]):
        a.bar(i+(k-1)*.25,n,width=.23,color=col,label=label if i==0 else None)
    ph=f[f.raw_call.eq("T2,U1") & f.junctions.eq(f.raw_call)]
    bottom=0
    classes=[("NM_001376368.1","#16696d"),("NM_001360392.1","#aa5734"),("Other chain","#9aa5ae")]
    for model,color in classes:
        mask=ph.matching_intervening_refseq.eq(model) if model!="Other chain" else ph.matching_intervening_refseq.eq("")
        n=int(mask.sum())
        b.bar(i,n,bottom=bottom,color=color,width=.65,label=model if i==0 else None)
        bottom+=n
for ax in (a,b):
    ax.set(xticks=range(len(use)),xticklabels=use.biosample.str[-3:],xlabel="Hippocampal biosample")
    ax.spines[["top","right"]].set_visible(False)
a.set(ylabel="Reads resolving both choices",title="a   Molecular phasing")
a.legend(frameon=False,fontsize=7)
b.set(ylabel="Reads with U1 and T2",title="b   Intervening splice junctions")
b.legend(frameon=False,fontsize=7)
for ext in ["pdf","svg"]:fig.savefig(root/f"fetal_tjp2_longread_figure.{ext}",bbox_inches="tight")
print("alignment",aligned.groupby("junctions").size().to_dict(),"raw",joint.groupby("raw_call").size().to_dict(),"matched",len(matched))
print(joint.groupby(["biosample","raw_call","junctions"],dropna=False).size())
